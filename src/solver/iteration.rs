use crate::element::Element;
use crate::element::jacobian::{inv_jacobian, jacobian};
use crate::element::shape::{dshape_dxi, gauss_points};
use crate::material::MATERIALS;
use crate::mesh::node::Node;
use crate::mesh::Vec2;
use crate::output::paraview::VtkWriter;
use crate::solver::{DAMPING, ENFORCE_DAMPING, THICKNESS};
use crate::solver::green_strain::compute_element_internal_force;
use crate::utils::boundary_condition::BoundaryCondition;
use crate::utils::{fetch_x0, smooth_step};

// iteration.rs created by m1556 in 2026/7/12 22:48
fn assemble_global_force(
    nodes: &mut [Node],
    elements: &[Element]
) {

    // 清零
    for n in nodes.iter_mut() {
        n.f_int = [0.0, 0.0];
        n.f_ext = [0.0, 0.0];
    }

    // 遍历单元
    for e in elements {
        let f_e = compute_element_internal_force(e, nodes);

        // scatter 到节点（核心）
        for i in 0..4 {
            let nid = e.nodes[i];

            nodes[nid].f_int[0] += f_e[i][0];
            nodes[nid].f_int[1] += f_e[i][1];
        }
    }
}

fn apply_body_force(nodes: &mut [Node], g: Vec2) {

    for n in nodes.iter_mut() {
        n.f_ext[0] += n.mass * g[0];
        n.f_ext[1] += n.mass * g[1];
    }
}

fn update_nodes(nodes: &mut Vec<Node>, dt: f64) {
    for n in nodes.iter_mut() {
        let (fdx, fdy) = if ENFORCE_DAMPING {
            // Rayleigh damping
            (DAMPING * n.mass * n.v_half[0], DAMPING * n.mass * n.v_half[1])
        } else {
            (0.0, 0.0)
        };

        let fx = n.f_ext[0] - n.f_int[0] - fdx;
        let fy = n.f_ext[1] - n.f_int[1] - fdy;

        // a = F / m
        assert!(n.mass > 0.0);
        n.a[0] = fx / n.mass;
        n.a[1] = fy / n.mass;

        // velocity update
        n.v_half[0] += n.a[0] * dt;
        n.v_half[1] += n.a[1] * dt;

        // position update
        n.u[0] += n.v_half[0] * dt;
        n.u[1] += n.v_half[1] * dt;

        n.x[0] = n.x0[0] + n.u[0];
        n.x[1] = n.x0[1] + n.u[1];
    }
}

fn initialize_mass(
    nodes: &mut [Node],
    elements: &mut [Element]
) {
    for node in nodes.iter_mut() {
        node.mass=0.0;
    }

    for elem in elements {
        let mut area = 0.0;

        for (xi,eta,w) in gauss_points() {
            let dN_dxi = dshape_dxi(xi, eta);
            let X = fetch_x0(elem, nodes);
            let J0 = jacobian(&X, &dN_dxi[0], &dN_dxi[1]);
            let (_, detJ0) = inv_jacobian(J0);
            
            area += detJ0 * w;
        }
        
        elem.area = area;
        let elem_mass = MATERIALS[elem.material_id].rho * area * THICKNESS;
        let nodal_mass = elem_mass / 4.0;
        for &nid in elem.nodes.iter() {
            nodes[nid].mass += nodal_mass;
        }
    }
}

fn apply_boundary_conditions(nodes: &mut [Node], bcs: &[BoundaryCondition], dt: f64, step: usize) {
    for bc in bcs {
        match bc {
            BoundaryCondition::Force { node, fx, fy } => {
                let factor = smooth_step(dt * step as f64, 1e-3);
                nodes[*node].f_ext[0] += fx * factor;
                nodes[*node].f_ext[1] += fy * factor;
            },
            _ => {}
        }
    }
}

fn enforce_constraints(
    nodes: &mut [Node],
    bcs: &[BoundaryCondition]
) {
    for bc in bcs {
        match bc {
            BoundaryCondition::Fixed { node } => {
                let n = &mut nodes[*node];
                n.u = [0.0; 2];
                n.v_half = [0.0; 2];
                n.a = [0.0; 2];
                n.x = n.x0;
            },
            _ => {}
        }
    }
}

fn initialize_explicit(
    nodes: &mut [Node],
    elements: &[Element],
    bcs: &[BoundaryCondition],
    dt: f64,
) {
    // 1. 计算初始内力
    assemble_global_force(nodes, elements);

    // 2. 施加初始外力
    apply_body_force(nodes, [0.0, -9.81]);
    apply_boundary_conditions(nodes, bcs, dt, 0);

    let damping = 100.0;

    // 3. 计算初始加速度
    for node in nodes.iter_mut() {
        // Rayleigh damping 
        let fdx = damping * node.mass * node.v_half[0];
        let fdy = damping * node.mass * node.v_half[1];

        let fx = node.f_ext[0] - node.f_int[0] - fdx;
        let fy = node.f_ext[1] - node.f_int[1] - fdy;

        assert!(node.mass > 0.0);
        node.a[0] = fx / node.mass;
        node.a[1] = fy / node.mass;
    }

    // 4. 初始化半步速度
    for node in nodes.iter_mut() {
        node.v_half[0] = node.v0[0] - 0.5 * dt * node.a[0];
        node.v_half[1] = node.v0[1] - 0.5 * dt * node.a[1];
    }

    enforce_constraints(nodes, bcs);
}

pub fn solve(writer: &VtkWriter, nodes: &mut Vec<Node>, elements: &mut Vec<Element>, bcs: &[BoundaryCondition], dt: f64, nstep: usize) {
    initialize_mass(nodes, elements);
    initialize_explicit(nodes, elements, bcs, dt);
    for _step in 0..nstep {

        // 1. 清空 + 重新计算内力
        assemble_global_force(nodes, elements);

        // 2. 外力
        apply_body_force(nodes, [0.0, -9.81]);

        // 3. 边界条件（略）
        apply_boundary_conditions(nodes, bcs, dt, _step);

        // 4. 动力学更新
        update_nodes(nodes, dt);

        enforce_constraints(nodes, bcs);

        writer.write_step(_step, dt, nodes, elements);
    }
}