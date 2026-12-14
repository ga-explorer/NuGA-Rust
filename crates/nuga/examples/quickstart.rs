//! cargo run --release -p nuga --example quickstart
use nuga::{Mat, Space};

fn main() -> nuga::Result<()> {
    let r3 = Space::euclidean(3)?;
    let plane = r3.subspace(&Mat::from_row_slice(3, 2, &[1., 0., 0., 1., 0., 0.]), 1.0, false)?;
    let v = r3.vector_from_slice(&[1.0, 2.0, 3.0])?;
    println!("plane = {}", plane.to_ga_text(None));
    println!("v ^ plane = {}", v.ga_op(&plane)?.to_ga_text(None));
    let rot = r3.rotation(&plane, std::f64::consts::FRAC_PI_2)?;
    println!("rotated e1 = {:?}", rot.map_vector(&nuga::Vector::from_vec(vec![1.0, 0.0, 0.0]))?.as_slice());
    Ok(())
}
