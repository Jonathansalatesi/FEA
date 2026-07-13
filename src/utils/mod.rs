pub mod boundary_condition;

use crate::element::Element;
use crate::mesh::node::Node;
use crate::mesh::Vec2;

// mod.rs created by m1556 in 2026/7/10 21:14
pub fn dndx(
    invj: [[f64;2];2],
    dndxi: &[f64;4],
    dndeta: &[f64;4],
) -> [[f64;4]; 2]{

    let mut nx = [0.0;4];
    let mut ny = [0.0;4];

    for i in 0..4 {
        nx[i] = invj[0][0]*dndxi[i] + invj[0][1]*dndeta[i];
        ny[i] = invj[1][0]*dndxi[i] + invj[1][1]*dndeta[i];
    }

    [nx, ny]
}

fn fetch(element: &Element, nodes: &[Node], f: fn(&Node) -> Vec2) -> [[f64; 2]; 4] {
    let nodes_index_from_element = element.nodes;
    let mut result = [[0.0; 2]; 4];
    for (i, &index_node) in nodes_index_from_element.iter().enumerate() {
        result[i] = f(&nodes[index_node]);
    }
    result
 }

pub fn fetch_x(element: &Element, nodes: &[Node]) -> [[f64; 2]; 4] {
    fetch(element, nodes, |node| node.get_x())
}

pub fn fetch_u(element: &Element, nodes: &[Node]) -> [[f64; 2]; 4] {
    fetch(element, nodes, |node| node.get_u())
}

pub fn fetch_x0(element: &Element, nodes: &[Node]) -> [[f64; 2]; 4] {
    fetch(element, nodes, |node| node.get_x0())
}

fn phi(x: f64) -> f64 {
    if x > 0.0 {
        (-1.0 / x).exp()
    } else {
        0.0
    }
}

pub fn smooth_step(x: f64, x0: f64) -> f64 {
    phi(x / x0) / (phi(x / x0) + phi(1.0 - x / x0))
}