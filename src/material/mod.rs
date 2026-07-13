// mod.rs created by m1556 in 2026/7/6 22:29
pub struct Material {   
    pub name: &'static str,
    pub rho: f64,
    pub young: f64,
    pub nu: f64,
}

// Plane stress
fn d_matrix(e: f64, nu: f64) -> [[f64;3];3] {
    let c = e / (1.0 - nu*nu);

    [
        [c, c*nu, 0.0],
        [c*nu, c, 0.0],
        [0.0, 0.0, c*(1.0 - nu)/2.0],
    ]
}

impl Material {
    pub fn new(name: &'static str, rho: f64, young: f64, nu: f64) -> Self {
        Material { name, rho, young, nu }
    }
    
    pub fn d_matrix(&self) -> [[f64;3];3] {
        d_matrix(self.young, self.nu)
    }
}


pub const MATERIALS: [Material; 1] = [
    Material {
        name: "Structural steel",
        rho: 7850.0,
        young: 1.2e+11,
        nu: 0.3,
    },
];