// node.rs created by m1556 in 2026/7/6 22:28
use crate::mesh::Vec2;

pub struct Node {
    pub id: usize,

    // Geometry
    pub x0: Vec2,
    pub x: Vec2,

    // Kinematics
    pub u: Vec2,

    pub v0: Vec2,       // velocity at t = 0

    // velocity at n - 1/2
    pub v_half: Vec2,
    pub a: Vec2,

    // Dynamics
    pub mass: f64,
    pub f_int: Vec2,
    pub f_ext: Vec2,
}

impl Node {
    pub fn get_u(&self) -> Vec2 { self.u }
    pub fn get_x(&self) -> Vec2 { self.v0 }
    pub fn get_x0(&self) -> Vec2 { self.x0 }

}