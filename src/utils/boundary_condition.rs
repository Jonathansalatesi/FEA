// boundary_condition.rs created by m1556 in 2026/7/10 21:50
#[derive(Clone)]
pub enum BoundaryCondition {
    Fixed {
        node:usize,
    },

    Force {
        node:usize,
        fx:f64,
        fy:f64,
    }
}