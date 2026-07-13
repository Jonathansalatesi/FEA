// mod.rs created by m1556 in 2026/7/10 21:10 
pub mod updated_lagrangian_small_strain;
pub mod green_strain;
pub mod iteration;

use crate::element::Element;
use crate::material::MATERIALS;

const THICKNESS: f64 = 1e-3;
const ENFORCE_DAMPING: bool = true;
const DAMPING: f64 = 100.0;

fn constitutive(strain: &[f64; 3], elem: &Element) -> [f64; 3] {
    let d_mat = MATERIALS[elem.material_id].d_matrix();
    let mut stress = [0.0; 3];
    for i in 0..3 {
        for j in 0..3 {
            stress[i] += d_mat[i][j] * strain[j];
        }
    }
    stress
}