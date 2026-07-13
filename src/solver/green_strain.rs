// green_strain.rs created by m1556 in 2026/7/10 22:25
use crate::element::Element;
use crate::element::jacobian::{inv_jacobian, jacobian};
use crate::element::shape::{gauss_points, dshape_dxi};
use crate::mesh::node::Node;
use crate::mesh::Vec2;
use crate::utils::{dndx, fetch_u, fetch_x0};
use super::{constitutive, THICKNESS};

// H = \nabla u
// u_x = \sum_i N_{i, x} u_i
fn displacement_gradient(
    nx: &[f64; 4],
    ny: &[f64; 4],
    u: &[[f64; 2]; 4]
) -> [[f64; 2]; 2] {
    let mut H = [[0.0; 2]; 2];
    for i in 0..4 {
        H[0][0] += u[i][0] * nx[i];
        H[0][1] += u[i][0] * ny[i];
        H[1][0] += u[i][1] * nx[i];
        H[1][1] += u[i][1] * ny[i];
    }
    H
}

// F = I + \nabla u
// E = (F^T F - I) / 2 defined by Green
// C = F^T F
fn green_strain(H: [[f64; 2]; 2]) -> ([[f64; 2]; 2], [f64; 3]) {
    let F = [
        [1.0 + H[0][0], H[0][1]],
        [H[1][0], 1.0 + H[1][1]]
    ];
    
    let C11 = F[0][0].powi(2) + F[1][0].powi(2);
    let C22 = F[0][1].powi(2) + F[1][1].powi(2);
    let C12 = F[0][0] * F[0][1] + F[1][0] * F[1][1];
    (
        F,
        [
            0.5 * (C11 - 1.0),
            0.5 * (C22 - 1.0),
            C12
        ]
    )
}

fn first_piola(
    F: [[f64; 2]; 2],       // F matrix
    S: [f64; 3]             // Strain
) -> [[f64; 2]; 2] {
    let Smat = [
        [S[0], S[2]],
        [S[2], S[1]]
    ];
    let mut P = [[0.0; 2]; 2];
    for i in 0..2 {
        for j in 0..2 {
            for k in 0..2 {
                P[i][j] += F[i][k] * Smat[k][j];
            }
        }
    }
    P
}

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
        
        // preprepared
        let dN_dxi = dshape_dxi(xi, eta);
        let X = fetch_x0(elem, nodes);
        let J0 = jacobian(&X, &dN_dxi[0], &dN_dxi[1]);
        let (inv_J0, detJ0) = inv_jacobian(J0);
        let dN_dX = dndx(inv_J0, &dN_dxi[0], &dN_dxi[1]);
        let u = fetch_u(elem, nodes);
        
        let H = displacement_gradient(&dN_dX[0], &dN_dX[1], &u);
        let (F, strain) = green_strain(H);
        let S = constitutive(&strain, elem);
        let P = first_piola(F, S);
        
        assert!(detJ0 > 0.0);
        let coeff = detJ0 * THICKNESS * w;
        for i in 0..4 {
            // G^T P
            f[i][0] += (dN_dX[0][i] * P[0][0] + dN_dX[1][i] * P[0][1]) * coeff;
            f[i][1] += (dN_dX[0][i] * P[1][0] + dN_dX[1][i] * P[1][1]) * coeff;
        }
    }

    f
}
