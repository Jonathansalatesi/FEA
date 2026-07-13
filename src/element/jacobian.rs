// jacobian.rs created by m1556 in 2026/7/7 7:52
pub fn jacobian(
    x: &[[f64;2];4],
    dndxi: &[f64;4],
    dndeta: &[f64;4],
) -> [[f64;2];2] {

    let mut j = [[0.0;2];2];

    for i in 0..4 {
        j[0][0] += dndxi[i] * x[i][0];
        j[0][1] += dndxi[i] * x[i][1];

        j[1][0] += dndeta[i] * x[i][0];
        j[1][1] += dndeta[i] * x[i][1];
    }

    j
}

pub fn inv_jacobian(j: [[f64;2];2]) -> ([[f64;2];2], f64) {
    let det = j[0][0]*j[1][1] - j[0][1]*j[1][0];

    let inv = [
        [ j[1][1]/det, -j[0][1]/det ],
        [-j[1][0]/det,  j[0][0]/det ],
    ];

    (inv, det)
}