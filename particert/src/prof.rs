//! Optional timing of the main steps (PARTICERT_PROFILE=1): CPU time summed
//! over threads, printed to stderr at the end of an analysis.

use std::collections::BTreeMap;
use std::sync::{Mutex, OnceLock};
use std::time::Instant;

fn on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("PARTICERT_PROFILE").is_some())
}

fn table() -> &'static Mutex<BTreeMap<&'static str, (f64, u64)>> {
    static T: OnceLock<Mutex<BTreeMap<&'static str, (f64, u64)>>> = OnceLock::new();
    T.get_or_init(|| Mutex::new(BTreeMap::new()))
}

/// Time `f` under `label` when profiling is on.
pub fn time<R>(label: &'static str, f: impl FnOnce() -> R) -> R {
    if !on() {
        return f();
    }
    let t = Instant::now();
    let r = f();
    let dt = t.elapsed().as_secs_f64();
    let mut m = table().lock().unwrap();
    let e = m.entry(label).or_insert((0.0, 0));
    e.0 += dt;
    e.1 += 1;
    r
}

/// Print and clear the table.
pub fn report() {
    if !on() {
        return;
    }
    let mut m = table().lock().unwrap();
    let mut v: Vec<_> = m.iter().map(|(k, x)| (*k, *x)).collect();
    v.sort_by(|a, b| b.1 .0.total_cmp(&a.1 .0));
    for (k, (s, n)) in v {
        eprintln!("PROFILE {k:28} {s:9.3} s  {n:6} calls");
    }
    m.clear();
}

/// Add `dt` seconds under `label` when profiling is on.
pub fn add(label: &'static str, dt: f64) {
    if !on() {
        return;
    }
    let mut m = table().lock().unwrap();
    let e = m.entry(label).or_insert((0.0, 0));
    e.0 += dt;
    e.1 += 1;
}
