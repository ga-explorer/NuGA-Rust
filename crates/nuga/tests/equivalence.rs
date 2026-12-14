//! Replays `fixtures/equivalence.json` (generated from NuGApy by `tools/gen_fixtures.py`).
use nuga::harness::{check_document, RTOL};

#[test]
fn python_equivalence() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../fixtures/equivalence.json");
    let doc = std::fs::read_to_string(path).expect("run tools/gen_fixtures.py first");
    let summary: serde_json::Value = serde_json::from_str(&check_document(&doc, RTOL)).unwrap();
    let out = concat!(env!("CARGO_MANIFEST_DIR"), "/../../fixtures/rust_report.json");
    std::fs::write(out, serde_json::to_string_pretty(&summary).unwrap()).unwrap();
    println!("{}", serde_json::to_string_pretty(&summary["by_op"]).unwrap());
    for f in summary["failures"].as_array().unwrap().iter().take(40) {
        println!("FAIL {} :: {}", f["id"], f["detail"]);
    }
    println!("passed {}/{}  median rel err {}  max rel err {}", summary["passed"], summary["cases"], summary["median_rel_error"], summary["max_rel_error"]);
    assert_eq!(summary["passed"], summary["cases"]);
}
