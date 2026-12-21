//! End-to-end parity tests against golden CSV outputs produced by the Python
//! reference implementation (`bench/generate_goldens.py`).

use std::path::PathBuf;

use openrdp::methods::siscan::NullModel;
use openrdp::scanner::{MethodKind, Scanner};

struct Case {
    name: &'static str,
    infile: &'static str,
    reference: Option<&'static str>,
    cfg: &'static str,
    methods: &'static [MethodKind],
}

const INTERNAL_ALL: &[MethodKind] = &[
    MethodKind::Rdp,
    MethodKind::Maxchi,
    MethodKind::Chimaera,
    MethodKind::Siscan,
    MethodKind::Bootscan,
];

const CASES: &[Case] = &[
    Case {
        name: "short_internal",
        infile: "reference/tests/short.fasta",
        reference: None,
        cfg: "reference/tests/test_short.ini",
        methods: INTERNAL_ALL,
    },
    Case {
        name: "short_ref_internal",
        infile: "reference/tests/short.fasta",
        reference: Some("reference/tests/short_ref.fasta"),
        cfg: "reference/tests/test_short.ini",
        methods: INTERNAL_ALL,
    },
    Case {
        name: "long_internal",
        infile: "reference/tests/long.fasta",
        reference: None,
        cfg: "reference/tests/test_long.ini",
        methods: &[
            MethodKind::Rdp,
            MethodKind::Maxchi,
            MethodKind::Chimaera,
            MethodKind::Siscan,
        ],
    },
    Case {
        name: "long_bootscan_ref",
        infile: "reference/tests/long.fasta",
        reference: Some("reference/tests/long_ref.fasta"),
        cfg: "reference/tests/test_long.ini",
        methods: &[MethodKind::Bootscan],
    },
    Case {
        name: "long_external",
        infile: "reference/tests/long.fasta",
        reference: None,
        cfg: "reference/tests/test_cfg.ini",
        methods: &[MethodKind::Geneconv, MethodKind::Threeseq],
    },
    Case {
        name: "hiv_internal",
        infile: "reference/tests/CRF_07_test.fasta",
        reference: None,
        cfg: "reference/tests/test_long.ini",
        methods: &[
            MethodKind::Rdp,
            MethodKind::Maxchi,
            MethodKind::Chimaera,
            MethodKind::Siscan,
        ],
    },
    Case {
        name: "hiv_bootscan_ref",
        infile: "reference/tests/CRF_07_test.fasta",
        reference: Some("reference/tests/CRF_07_ref.fasta"),
        cfg: "reference/tests/test_long.ini",
        methods: &[MethodKind::Bootscan],
    },
    Case {
        name: "hiv_external",
        infile: "reference/tests/CRF_07_test.fasta",
        reference: None,
        cfg: "reference/tests/test_cfg.ini",
        methods: &[MethodKind::Geneconv, MethodKind::Threeseq],
    },
];

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn parse_csv(text: &str) -> Vec<Vec<String>> {
    text.lines()
        .skip(1)
        .filter(|l| !l.trim().is_empty())
        .map(|l| l.split(',').map(|s| s.to_string()).collect())
        .collect()
}

fn close(a: f64, b: f64) -> bool {
    approx::relative_eq!(a, b, epsilon = 1e-12, max_relative = 1e-9)
}

#[test]
fn parity_with_python_goldens() {
    for case in CASES {
        let golden_path = root()
            .join("tests")
            .join("golden")
            .join(format!("{}.csv", case.name));
        assert!(
            golden_path.exists(),
            "missing golden {} - run `python3 bench/generate_goldens.py`",
            golden_path.display()
        );
        let golden = std::fs::read_to_string(&golden_path).unwrap();

        let cfg_path = root().join(case.cfg);
        let infile = root().join(case.infile);
        let reference = case.reference.map(|r| root().join(r));

        let mut scanner = Scanner::new(
            Some(cfg_path.as_path()),
            case.methods.to_vec(),
            false,
            3,
            100,
        )
        .unwrap();
        // Goldens come from the Python reference, which uses the Monte Carlo null.
        scanner.siscan_null = NullModel::Permutation;
        let results = scanner.run_scans(infile, reference).unwrap();

        let mut actual_csv = Vec::new();
        results.write_csv(&mut actual_csv).unwrap();
        let actual = String::from_utf8(actual_csv).unwrap();

        let expected_rows = parse_csv(&golden);
        let actual_rows = parse_csv(&actual);
        assert_eq!(
            expected_rows.len(),
            actual_rows.len(),
            "event count mismatch for {}",
            case.name
        );

        for (i, (e, a)) in expected_rows.iter().zip(actual_rows.iter()).enumerate() {
            assert_eq!(e.len(), 7, "malformed golden row in {}", case.name);
            assert_eq!(a.len(), 7, "malformed actual row in {}", case.name);
            for field in 0..6 {
                assert_eq!(
                    e[field], a[field],
                    "field {} mismatch at row {} for {}: {:?} vs {:?}",
                    field, i, case.name, e, a
                );
            }
            match (e[6].parse::<f64>(), a[6].parse::<f64>()) {
                (Ok(ev), Ok(av)) => assert!(
                    close(ev, av),
                    "pvalue mismatch at row {} for {}: {} vs {}",
                    i,
                    case.name,
                    ev,
                    av
                ),
                _ => assert_eq!(
                    e[6], a[6],
                    "pvalue string mismatch at row {} for {}",
                    i, case.name
                ),
            }
        }

        eprintln!("  {}: {} events matched", case.name, actual_rows.len());
    }
}
