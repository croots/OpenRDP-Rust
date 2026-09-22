//! INI configuration handling, matching Python's `configparser` usage.

use std::collections::BTreeMap;
use std::io;

/// Parsed INI configuration. Section and option lookup mirrors
/// `configparser.ConfigParser` with the default `optionxform` (keys lowercased).
#[derive(Clone, Debug, Default)]
pub struct Config {
    sections: Vec<(String, BTreeMap<String, String>)>,
}

impl Config {
    pub fn parse(text: &str) -> Self {
        let mut sections: Vec<(String, BTreeMap<String, String>)> = Vec::new();
        let mut current: Option<usize> = None;

        for raw in text.lines() {
            let line = raw.trim();
            if line.is_empty() || line.starts_with(';') || line.starts_with('#') {
                continue;
            }
            if line.starts_with('[') && line.ends_with(']') {
                let name = line[1..line.len() - 1].trim().to_string();
                sections.push((name, BTreeMap::new()));
                current = Some(sections.len() - 1);
                continue;
            }
            if let Some(eq) = line.find('=') {
                if let Some(idx) = current {
                    let key = line[..eq].trim().to_lowercase();
                    let value = line[eq + 1..].trim().to_string();
                    sections[idx].1.insert(key, value);
                }
            }
        }

        Config { sections }
    }

    pub fn from_file<P: AsRef<std::path::Path>>(path: P) -> io::Result<Self> {
        let text = std::fs::read_to_string(path)?;
        Ok(Config::parse(&text))
    }

    pub fn section(&self, name: &str) -> Option<&BTreeMap<String, String>> {
        self.sections
            .iter()
            .find(|(n, _)| n == name)
            .map(|(_, m)| m)
    }

    pub fn get(&self, section: &str, key: &str) -> Option<&str> {
        self.section(section)
            .and_then(|m| m.get(key))
            .map(|s| s.as_str())
    }

    /// Return a section as an owned map, or an empty map if absent.
    pub fn section_map(&self, name: &str) -> BTreeMap<String, String> {
        self.section(name).cloned().unwrap_or_default()
    }
}

/// parse a Python-like integer (`int(value)`), falling back to `default`.
pub fn get_int(map: &BTreeMap<String, String>, key: &str, default: i64) -> i64 {
    map.get(key)
        .and_then(|v| v.trim().parse::<i64>().ok())
        .unwrap_or(default)
}

/// parse a Python-like float (`float(value)`), falling back to `default`.
pub fn get_float(map: &BTreeMap<String, String>, key: &str, default: f64) -> f64 {
    map.get(key)
        .and_then(|v| v.trim().parse::<f64>().ok())
        .unwrap_or(default)
}

/// parse a Python-like boolean compared against a string literal.
pub fn get_bool_str(
    map: &BTreeMap<String, String>,
    key: &str,
    truthy: &str,
    default: bool,
) -> bool {
    match map.get(key).map(|s| s.as_str()) {
        Some(v) => v == truthy,
        None => default,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_default_config() {
        let cfg = Config::parse(include_str!("../default.ini"));
        assert_eq!(cfg.get("MaxChi", "win_size"), Some("100"));
        assert_eq!(cfg.get("RDP", "window_size"), Some("60"));
        assert_eq!(cfg.get("Siscan", "strip_gaps"), Some("True"));
    }
}
