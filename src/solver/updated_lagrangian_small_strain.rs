// ul created by m1556 in 2026/7/10 21:11

use crate::element::Element;
use crate::material::MATERIALS;
use crate::mesh::node::Node;
use crate::element::{shape::{dshape_dxi, gauss_points}, jacobian::{jacobian, inv_jacobian}};
use crate::mesh::Vec2;
use crate::utils::{dndx, fetch_x, fetch_u, boundary_condition::BoundaryCondition};
use crate::output::paraview::VtkWriter;
use super::{DAMPING, ENFORCE_DAMPING, THICKNESS, constitutive};

// B matrix
fn shape_matrix(xi: f64, eta: f64, elem: &Element, nodes: &[Node]) -> ([[f64; 8]; 3], f64) {
    let dN_dxi = dshape_dxi(xi, eta);
    let x = fetch_x(elem, nodes);
    let J = jacobian(&x, &dN_dxi[0], &dN_dxi[1]);
    let (inv_J, detJ) = inv_jacobian(J);
    let dN_dx = dndx(inv_J, &dN_dxi[0], &dN_dxi[1]);
    let mut B = [[0.0; 8]; 3];
    
    for i in 0..3 {
        B[0][2 * i] = dN_dx[0][i];
        B[1][2 * i + 1] = dN_dx[1][i];
        B[2][2 * i] = dN_dx[1][i];
        B[2][2 * i + 1] = dN_dx[0][i];
    }

    (B, detJ)
}

fn B_mul_u(B: &[[f64; 8]; 3], elem: &Element, nodes: &[Node]) -> [f64; 3] {
    let mut strain = [0.0; 3];
    let x = fetch_u(elem, nodes);
    for i in 0..3usize {
        for j in 0..8usize {
            strain[i] += B[i][j] * x[j / 2][j % 2];
        }
    }
    strain
}

fn B_T_mul_sigma(B: &[[f64; 8]; 3], stress: &[f64; 3]) -> [[f64; 2]; 4] {
    let mut result = [[0.0; 2]; 4];
    for i in 0..8 {
        for j in 0..3 {
            result[i/2][i%2] += stress[j] * B[j][i];
        }
    }

    result
}

// To calculate the internal force by integral
pub fn compute_element_internal_force(
    elem: &Element,
    nodes: &[Node]
) -> [Vec2; 4] {

    // 每个节点2自由度
    let mut f = [[0.0, 0.0]; 4];

    // ---- 伪代码核心 ----
    // 高斯积分
    for gp in gauss_points() {

        let (xi, eta, w) = gp;

        // let N = shape(xi, eta);
        let (B, detJ) = shape_matrix(xi, eta, &elem, nodes);
        let strain = B_mul_u(&B, elem, nodes);
        let stress = constitutive(&strain, elem);

        let bt_sigma = B_T_mul_sigma(&B, &stress);
        
        assert!(detJ > 0.0);

        for i in 0..4 {
            f[i][0] += bt_sigma[i][0] * detJ * THICKNESS * w;
            f[i][1] += bt_sigma[i][1] * detJ * THICKNESS * w;
        }
    }

    f
}