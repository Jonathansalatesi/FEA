mod material;
mod mesh;
mod element;
mod solver;
mod utils;
mod output;

use crate::mesh::node::Node;
use crate::element::Element;
use crate::output::paraview::VtkWriter;
use crate::solver::iteration::solve;
use crate::utils::boundary_condition::BoundaryCondition;

fn main() {
    // 现在考虑问题如下：
    // 一个单个的杆，左端固定支撑，右端承受一个1000N的拉力；
    // 网格结构如下：
    // 横向网格共有20个，纵向网格有3个，所有网格为正方形，网格的边长为1e-2m。
    // 由此可知，板的长为2e-1，宽为3e-2。求解拉伸后1s内整个板子的位移情况，并用paraview可视化。
    // 共计60个单元，和84个节点，节点编号顺序如下：
    // 第一层纵向网格节点编号：0 -> 20
    // 第二层纵向网格节点编号：21 -> 41
    // 第三层纵向网格节点编号：42 -> 62
    // 第四层纵向网格节点编号：63 -> 83

    // ---------------- generate nodes ----------------
    let nx = 20;
    let ny = 3;

    let dx = 1e-2;
    let dy = 1e-2;

    let mut nodes = Vec::<Node>::new();
    let mut id = 0;
    for j in 0..=ny {
        for i in 0..=nx {
            let x = i as f64 * dx;
            let y = j as f64 * dy;
            nodes.push(Node {
                id,

                x0: [x, y],
                x: [x, y],

                u: [0.0, 0.0],

                v0: [0.0, 0.0],
                v_half: [0.0, 0.0],

                a: [0.0, 0.0],

                mass: 0.0,

                f_int: [0.0, 0.0],
                f_ext: [0.0, 0.0],

            });

            id += 1;
        }
    }

    // ---------------- generate elements ----------------
    let mut elements = Vec::<Element>::new();
    let mut eid = 0;
    for j in 0..ny {
        for i in 0..nx {
            let n1 = j * (nx + 1) + i;
            let n2 = n1 + 1;
            let n4 = n1 + (nx + 1);
            let n3 = n4 + 1;

            elements.push(
                Element {
                    id: eid,
                    nodes: [
                        n1,
                        n2,
                        n3,
                        n4,
                    ],
                    material_id: 0,
                    area: 0.0,
                }
            );

            eid += 1;
        }
    }

    // ---------------- fixed boundary ----------------
    let mut bcs = Vec::<BoundaryCondition>::new();
    for j in 0..=ny {
        let node = j * (nx + 1);
        bcs.push(
            BoundaryCondition::Fixed {
                node
            }
        );
    }

    // ---------------- nodal force boundary ----------------
    let total_force = 1000.0;
    let right_nodes = ny + 1;
    let f = total_force / right_nodes as f64;
    for j in 0..=ny {
        let node = j * (nx + 1) + nx;

        bcs.push(
            BoundaryCondition::Force {
                node,
                fx: f,
                fy: 0.0,
            }
        );
    }

    // ---------------- solve ----------------
    // dt = 0.8 * L_min / (E / rho).sqrt();
    let dt = 1e-6;
    let writer=VtkWriter::new(
        "output",
        20,
    );
    solve(&writer, &mut nodes, &mut elements, &bcs, dt, 1e+5 as usize);
}