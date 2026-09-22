//! MT19937-based random number generators that reproduce the exact streams of
//! numpy's legacy `RandomState` and CPython's `random` module.
//!
//! Reproducing these streams is what allows the Rust port to match the Python
//! reference outputs for the stochastic methods (Bootscan and SiScan).

/// The core MT19937 generator.
#[derive(Clone)]
pub struct Mt19937 {
    state: [u32; 624],
    pos: usize,
}

impl Mt19937 {
    /// Seed using the MT19937 `init_genrand` procedure (numpy's
    /// `RandomState.seed(int)`).
    pub fn from_seed(seed: u32) -> Self {
        let mut state = [0u32; 624];
        let mut s = seed;
        for (i, slot) in state.iter_mut().enumerate() {
            *slot = s;
            s = 1_812_433_253u32
                .wrapping_mul(s ^ (s >> 30))
                .wrapping_add(i as u32 + 1);
        }
        Mt19937 { state, pos: 624 }
    }

    /// Seed using `init_by_array` (CPython's `random.seed(int)`).
    pub fn from_key(key: &[u32]) -> Self {
        let mut mt = Self::from_seed(19650218);
        let key = if key.is_empty() { &[0u32][..] } else { key };

        let mut i = 1usize;
        let mut j = 0usize;
        let k = 624.max(key.len());
        for _ in 0..k {
            mt.state[i] = (mt.state[i]
                ^ ((mt.state[i - 1] ^ (mt.state[i - 1] >> 30)).wrapping_mul(1_664_525)))
            .wrapping_add(key[j])
            .wrapping_add(j as u32);
            i += 1;
            j += 1;
            if i >= 624 {
                mt.state[0] = mt.state[623];
                i = 1;
            }
            if j >= key.len() {
                j = 0;
            }
        }
        for _ in 0..623 {
            mt.state[i] = (mt.state[i]
                ^ ((mt.state[i - 1] ^ (mt.state[i - 1] >> 30)).wrapping_mul(1_566_083_941)))
            .wrapping_sub(i as u32);
            i += 1;
            if i >= 624 {
                mt.state[0] = mt.state[623];
                i = 1;
            }
        }
        mt.state[0] = 0x8000_0000;
        mt.pos = 624;
        mt
    }

    #[inline]
    fn twist(&mut self) {
        for i in 0..624 {
            let y = (self.state[i] & 0x8000_0000) | (self.state[(i + 1) % 624] & 0x7fff_ffff);
            self.state[i] = self.state[(i + 397) % 624] ^ (y >> 1);
            if y & 1 != 0 {
                self.state[i] ^= 0x9908_b0df;
            }
        }
        self.pos = 0;
    }

    #[inline]
    pub fn gen_u32(&mut self) -> u32 {
        if self.pos >= 624 {
            self.twist();
        }
        let mut y = self.state[self.pos];
        self.pos += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^= y >> 18;
        y
    }
}

/// Mask of the form `2^k - 1` with `2^k` the smallest power of two >= `n`.
#[inline]
fn next_pow2_mask(n: u32) -> u32 {
    let mut mask = n.saturating_sub(1);
    mask |= mask >> 1;
    mask |= mask >> 2;
    mask |= mask >> 4;
    mask |= mask >> 8;
    mask |= mask >> 16;
    mask
}

/// numpy legacy `RandomState` compatible generator.
#[derive(Clone)]
pub struct NumpyRng {
    mt: Mt19937,
}

impl NumpyRng {
    pub fn new(seed: u32) -> Self {
        NumpyRng {
            mt: Mt19937::from_seed(seed),
        }
    }

    /// A raw 32-bit draw.
    #[inline]
    pub fn raw_u32(&mut self) -> u32 {
        self.mt.gen_u32()
    }

    /// `numpy.random.random_sample` (53-bit double).
    pub fn random_sample(&mut self) -> f64 {
        let a = self.mt.gen_u32() >> 5;
        let b = self.mt.gen_u32() >> 6;
        (a as f64 * 67_108_864.0 + b as f64) / 9_007_199_254_740_992.0
    }

    /// `numpy.random.randint(0, high)` using the legacy 32-bit masked
    /// rejection algorithm.
    pub fn randint(&mut self, high: u32) -> u32 {
        debug_assert!(high > 0);
        let mask = next_pow2_mask(high);
        loop {
            let v = self.mt.gen_u32() & mask;
            if v < high {
                return v;
            }
        }
    }

    /// In-place Fisher-Yates shuffle, matching `numpy.random.shuffle`.
    pub fn shuffle<T>(&mut self, arr: &mut [T]) {
        let n = arr.len();
        for i in (1..n).rev() {
            let j = self.randint(i as u32 + 1) as usize;
            arr.swap(i, j);
        }
    }

    /// `numpy.random.permutation(n)` for an integer argument.
    pub fn permutation(&mut self, n: usize) -> Vec<usize> {
        let mut arr: Vec<usize> = (0..n).collect();
        self.shuffle(&mut arr);
        arr
    }
}

/// CPython `random.Random` compatible generator.
#[derive(Clone)]
pub struct PyRng {
    mt: Mt19937,
}

impl PyRng {
    pub fn new(seed: i64) -> Self {
        let mag = seed.unsigned_abs();
        let mut key = Vec::new();
        if mag == 0 {
            key.push(0);
        } else {
            let mut v = mag;
            while v > 0 {
                key.push((v & 0xffff_ffff) as u32);
                v >>= 32;
            }
        }
        PyRng {
            mt: Mt19937::from_key(&key),
        }
    }

    /// CPython `random.random()`.
    pub fn random(&mut self) -> f64 {
        let a = self.mt.gen_u32() >> 5;
        let b = self.mt.gen_u32() >> 6;
        (a as f64 * 67_108_864.0 + b as f64) / 9_007_199_254_740_992.0
    }

    /// CPython `random.getrandbits(k)` for `k <= 32`.
    pub fn getrandbits(&mut self, k: u32) -> u32 {
        debug_assert!((1..=32).contains(&k));
        self.mt.gen_u32() >> (32 - k)
    }

    /// CPython `random._randbelow(n)`.
    pub fn randbelow(&mut self, n: usize) -> usize {
        if n == 0 {
            return 0;
        }
        let k = usize::BITS - n.leading_zeros();
        loop {
            let r = self.getrandbits(k) as usize;
            if r < n {
                return r;
            }
        }
    }

    /// CPython `random.choice` on a sequence of length `n`.
    pub fn choice_index(&mut self, n: usize) -> usize {
        self.randbelow(n)
    }

    /// In-place Fisher-Yates shuffle, matching `random.shuffle`.
    pub fn shuffle<T>(&mut self, arr: &mut [T]) {
        let n = arr.len();
        for i in (1..n).rev() {
            let j = self.randbelow(i + 1);
            arr.swap(i, j);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numpy_raw_stream() {
        let mut rng = NumpyRng::new(3);
        let got: Vec<u32> = (0..5).map(|_| rng.raw_u32()).collect();
        assert_eq!(
            got,
            vec![2365658986, 303761048, 3041471737, 3607553667, 1249426360]
        );
    }

    #[test]
    fn numpy_randint() {
        let mut rng = NumpyRng::new(3);
        let got: Vec<u32> = (0..12).map(|_| rng.randint(6)).collect();
        assert_eq!(got, vec![2, 0, 1, 3, 0, 0, 0, 5, 5, 3, 2, 3]);

        let mut rng = NumpyRng::new(3);
        let got: Vec<u32> = (0..8).map(|_| rng.randint(200)).collect();
        assert_eq!(got, vec![106, 152, 131, 184, 0, 21, 147, 107]);
    }

    #[test]
    fn numpy_random_sample() {
        let mut rng = NumpyRng::new(3);
        assert!((rng.random_sample() - 0.5507979025745755).abs() < 1e-16);
    }

    #[test]
    fn numpy_permutation() {
        let mut rng = NumpyRng::new(3);
        assert_eq!(rng.permutation(6), vec![3, 5, 4, 1, 0, 2]);
    }

    #[test]
    fn py_random() {
        let mut rng = PyRng::new(3);
        assert!((rng.random() - 0.23796462709189137).abs() < 1e-16);
    }

    #[test]
    fn py_choice_and_shuffle() {
        let mut rng = PyRng::new(3);
        let got: Vec<usize> = (0..10).map(|_| rng.choice_index(3)).collect();
        assert_eq!(got, vec![0, 2, 2, 0, 1, 2, 1, 2, 2, 0]);

        let mut rng = PyRng::new(3);
        let mut arr = vec![0usize, 1, 2, 3];
        rng.shuffle(&mut arr);
        assert_eq!(arr, vec![3, 0, 2, 1]);
    }
}
