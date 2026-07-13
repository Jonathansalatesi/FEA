// mod.rs created by m1556 in 2026/7/7 7:50
pub mod shape;
pub mod jacobian;

pub struct Element {
    pub id: usize,
    pub nodes: [usize; 4],
    pub material_id: usize,
    pub area: f64,
}