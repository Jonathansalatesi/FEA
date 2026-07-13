// paraview.rs created by m1556 in 2026/7/10 21:53
use std::fs::{File,create_dir_all};
use std::io::{BufWriter,Write};
use crate::element::Element;
use crate::mesh::node::Node;

pub struct VtkWriter{
    output_dir:String,
    output_interval:usize,
}

impl VtkWriter {
    pub fn new(dir: &str, interval: usize) -> Self {
        create_dir_all(dir).unwrap();

        Self {
            output_dir: dir.to_string(),
            output_interval: interval,
        }
    }

    pub fn write_step(
        &self,
        step: usize,
        dt: f64,
        nodes: &[Node],
        elements: &[Element],
    ) {
        if step % self.output_interval != 0 {
            return;
        }

        let filename = format!("{}/frame_{:05}.vtu", self.output_dir, step);

        self.write_vtu(&filename, nodes, elements).unwrap();

        self.write_pvd(step, dt).unwrap();
    }

    pub fn write_vtu(
        &self,
        filename: &str,
        nodes: &[Node],
        elements: &[Element],
    ) -> std::io::Result<()> {
        let file = File::create(filename)?;
        let mut w = BufWriter::new(file);

        writeln!(
            w,
            r#"<?xml version="1.0"?>"#
        )?;

        writeln!(
            w,
            r#"<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">"#
        )?;
        writeln!(w, "<UnstructuredGrid>")?;

        writeln!(
            w,
            r#"<Piece NumberOfPoints="{}" NumberOfCells="{}">"#,
            nodes.len(),
            elements.len(),
        )?;

        writeln!(w, "<Points>")?;
        writeln!(
            w,
            r#"<DataArray type="Float64" NumberOfComponents="3" format="ascii">"#
        )?;

        for n in nodes {
            writeln!(w, "{} {} 0", n.x[0], n.x[1])?;
        }

        writeln!(w, "</DataArray>")?;
        writeln!(w, "</Points>")?;

        writeln!(w, "<Cells>")?;
        writeln!(
            w,
            r#"<DataArray type="Int32" Name="connectivity" format="ascii">"#
        )?;

        for e in elements {
            writeln!(w, "{} {} {} {}", e.nodes[0], e.nodes[1], e.nodes[2], e.nodes[3])?;
        }

        writeln!(w, "</DataArray>")?;

        writeln!(
            w,
            r#"<DataArray type="Int32" Name="offsets" format="ascii">"#
        )?;

        let mut offset = 0;

        for _ in elements {
            offset += 4;
            writeln!(w, "{}", offset)?;
        }

        writeln!(w, "</DataArray>")?;
        writeln!(
            w,
            r#"<DataArray type="UInt8" Name="types" format="ascii">"#
        )?;

        for _ in elements {
            writeln!(w, "9")?;
        }

        writeln!(w, "</DataArray>")?;
        writeln!(w, "</Cells>")?;

        writeln!(w, "<PointData>")?;
        writeln!(
            w,
            r#"<DataArray type="Float64" Name="Displacement" NumberOfComponents="3" format="ascii">"#
        )?;

        for n in nodes {
            writeln!(w, "{} {} 0", n.u[0], n.u[1])?;
        }

        writeln!(w, "</DataArray>")?;

        writeln!(
            w,
            r#"<DataArray type="Float64" Name="Velocity" NumberOfComponents="3" format="ascii">"#
        )?;

        for n in nodes {
            writeln!(w, "{} {} 0", n.v_half[0], n.v_half[1])?;
        }

        writeln!(w, "</DataArray>")?;

        writeln!(
            w,
            r#"<DataArray type="Float64" Name="Acceleration" NumberOfComponents="3" format="ascii">"#
        )?;

        for n in nodes {
            writeln!(w, "{} {} 0", n.a[0], n.a[1])?;
        }

        writeln!(w, "</DataArray>")?;

        writeln!(
            w,
            r#"<DataArray type="Float64" Name="Mass" format="ascii">"#
        )?;

        for n in nodes {
            writeln!(w, "{}", n.mass)?;
        }

        writeln!(w, "</DataArray>")?;

        writeln!(w, "</PointData>")?;

        writeln!(w, "<CellData>")?;
        writeln!(w, "</CellData>")?;

        writeln!(w, "</Piece>")?;
        writeln!(w, "</UnstructuredGrid>")?;
        writeln!(w, "</VTKFile>")?;

        Ok(())
    }

    pub fn write_pvd(
        &self,
        step: usize,
        dt: f64,
    ) -> std::io::Result<()> {
        let filename = format!("{}/result.pvd", self.output_dir);

        let file = File::create(filename)?;

        let mut w = BufWriter::new(file);

        writeln!(w, r#"<?xml version="1.0"?>"#)?;

        writeln!(
            w,
            r#"<VTKFile type="Collection" version="0.1">"#
        )?;

        writeln!(w, "<Collection>")?;

        let mut i = 0;

        while i <= step {
            writeln!(
                w,
                r#"<DataSet timestep="{}" file="frame_{:05}.vtu"/>"#,
                i as f64 * dt,
                i,
            )?;

            i += self.output_interval;
        }

        writeln!(w, "</Collection>")?;

        writeln!(w, "</VTKFile>")?;

        Ok(())
    }
}