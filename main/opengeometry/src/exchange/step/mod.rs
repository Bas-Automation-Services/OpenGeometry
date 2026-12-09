mod assembly;
mod body;
mod entities;
mod product;
mod report;
#[cfg(test)]
mod tests;
mod wrapped;

pub use assembly::{StepInstance, StepPart};
pub(crate) use report::{StepBodyInput, StepExportFailure};
pub use report::{StepBodyReport, StepExportReport, StepReport, StepSkipped};

use super::preflight::preflight;
use super::unit::Scale;
use crate::brep::{BrepEnvelope, GeometryError};
use crate::exchange::part21::Part21Writer;
use assembly::{emit_assembly, AssemblyInput};
use body::{emit_body, BodyEmission};
use product::{emit_context, emit_products, emit_representations};

pub fn export_step(brep: &BrepEnvelope, unit: &str) -> Result<(String, StepReport), GeometryError> {
    export_step_in(brep, "metre", unit)
}

pub fn export_step_in(
    brep: &BrepEnvelope,
    model_unit: &str,
    unit: &str,
) -> Result<(String, StepReport), GeometryError> {
    let (text, report) = export_bodies(
        &[StepBodyInput {
            og_id: &brep.id,
            shape_id: &brep.id,
            shape_revision: brep.revision,
            brep,
        }],
        model_unit,
        unit,
        "Y",
        &brep.id,
        "1970-01-01T00:00:00",
        Vec::new(),
    )
    .map_err(|failure| failure.error)?;
    Ok((
        text,
        StepReport {
            schema_version: 2,
            revision: brep.revision.to_string(),
            length_unit: unit.into(),
            quality: brep.quality.clone(),
            faces: report.faces,
            edges: report.edges,
            solids: report.solids,
            cavity_shells: report.cavity_shells,
            collapsed_chart_uses: report.collapsed_chart_uses,
            geometric_tolerance: report.geometric_tolerance,
            exchange_error_bound: report.exchange_error_bound,
            validation_level: report.validation_level,
        },
    ))
}

pub fn export_step_assembly_in(
    name: &str,
    parts: &[StepPart<'_>],
    instances: &[StepInstance<'_>],
    model_unit: &str,
    unit: &str,
) -> Result<(String, StepExportReport), GeometryError> {
    if let Some(instance) = instances
        .iter()
        .find(|instance| instance.part >= parts.len())
    {
        return Err(GeometryError::InvalidGeometry(format!(
            "STEP instance {} names part {} of {}",
            instance.name,
            instance.part,
            parts.len()
        )));
    }
    let bodies = parts
        .iter()
        .map(|part| StepBodyInput {
            og_id: part.name,
            shape_id: &part.brep.id,
            shape_revision: part.brep.revision,
            brep: part.brep,
        })
        .collect::<Vec<_>>();
    let header = StepHeader {
        model_unit,
        unit,
        up_axis: "Z",
        name,
        timestamp: "1970-01-01T00:00:00",
    };
    let assembly = AssemblyInput {
        name,
        parts,
        instances,
    };
    write_step(
        &bodies,
        &header,
        Vec::new(),
        |writer, emitted, context, scale| {
            emit_assembly(writer, &assembly, emitted, context, scale);
            parts.len() + 1
        },
    )
    .map_err(|failure| failure.error)
}

pub(crate) fn export_bodies(
    bodies: &[StepBodyInput<'_>],
    model_unit: &str,
    unit: &str,
    up_axis: &str,
    name: &str,
    timestamp: &str,
    skipped: Vec<StepSkipped>,
) -> Result<(String, StepExportReport), StepExportFailure> {
    let header = StepHeader {
        model_unit,
        unit,
        up_axis,
        name,
        timestamp,
    };
    write_step(bodies, &header, skipped, |writer, emitted, context, _| {
        let representations = emit_representations(writer, emitted, context);
        let names = bodies.iter().map(|body| body.og_id).collect::<Vec<_>>();
        emit_products(writer, &names, &representations);
        bodies.len()
    })
}

struct StepHeader<'a> {
    model_unit: &'a str,
    unit: &'a str,
    up_axis: &'a str,
    name: &'a str,
    timestamp: &'a str,
}

fn write_step(
    bodies: &[StepBodyInput<'_>],
    header: &StepHeader<'_>,
    skipped: Vec<StepSkipped>,
    emit_structure: impl FnOnce(&mut Part21Writer, &[BodyEmission], usize, Scale) -> usize,
) -> Result<(String, StepExportReport), StepExportFailure> {
    let unit = header.unit;
    let scale = Scale::between(header.model_unit, unit)?;
    if bodies.is_empty() {
        return Err(
            GeometryError::InvalidGeometry("STEP export has no solid bodies".into()).into(),
        );
    }
    let mut writer = Part21Writer::new("AUTOMOTIVE_DESIGN");
    writer.set_file_name(header.name);
    writer.set_timestamp(header.timestamp);
    writer.set_description("OpenGeometry analytic BRep");
    let context2 =
        writer.add_entity("(GEOMETRIC_REPRESENTATION_CONTEXT(2) REPRESENTATION_CONTEXT('',''))");
    let emitted = add_bodies(&mut writer, bodies, scale, context2)?;
    let bound = emitted
        .iter()
        .map(|body| body.exchange_bound)
        .fold(0.0_f64, f64::max);
    let context = emit_context(&mut writer, unit, bound, scale);
    let products = emit_structure(&mut writer, &emitted, context, scale);
    let entities = writer.entity_count();
    if entities > 2_000_000 {
        return Err(
            GeometryError::LimitExceeded("STEP file exceeds 2,000,000 entities".into()).into(),
        );
    }
    let text = writer.build()?;
    let body_reports = step_body_reports(bodies, &emitted, scale);
    let report = StepExportReport {
        unit: unit.into(),
        up_axis: header.up_axis.into(),
        timestamp: header.timestamp.into(),
        products,
        solids: emitted.iter().map(|body| body.solids.len()).sum(),
        faces: emitted.iter().map(|body| body.faces).sum(),
        edges: emitted.iter().map(|body| body.edges).sum(),
        cavity_shells: emitted.iter().map(|body| body.cavity_shells).sum(),
        collapsed_chart_uses: emitted.iter().map(|body| body.collapsed_chart_uses).sum(),
        fitted_curves: emitted.iter().map(|body| body.fitted_curves).sum(),
        pcurveless_edges: emitted.iter().map(|body| body.pcurveless_edges).sum(),
        entities,
        bytes: text.len(),
        exchange_error_bound: bound * scale,
        geometric_tolerance: bodies
            .iter()
            .map(|body| body.brep.accuracy.geometric)
            .fold(0.0_f64, f64::max)
            * scale,
        validation_level: "structure, sampled residuals and Part-21 references",
        bodies: body_reports,
        skipped,
    };
    Ok((text, report))
}

fn add_bodies(
    writer: &mut Part21Writer,
    bodies: &[StepBodyInput<'_>],
    scale: Scale,
    context2: usize,
) -> Result<Vec<BodyEmission>, StepExportFailure> {
    let mut emitted = Vec::with_capacity(bodies.len());
    for (index, input) in bodies.iter().enumerate() {
        let body = preflight(input.brep, scale.ratio())
            .and_then(|initial_bound| emit_body(writer, input.brep, scale, context2, initial_bound))
            .map_err(|error| StepExportFailure {
                body_index: Some(index),
                error,
            })?;
        emitted.push(body);
    }
    Ok(emitted)
}

fn step_body_reports(
    bodies: &[StepBodyInput<'_>],
    emitted: &[BodyEmission],
    scale: Scale,
) -> Vec<StepBodyReport> {
    bodies
        .iter()
        .zip(emitted)
        .map(|(input, output)| StepBodyReport {
            og_id: input.og_id.into(),
            shape_id: input.shape_id.into(),
            shape_revision: input.shape_revision,
            solids: output.solids.len(),
            faces: output.faces,
            edges: output.edges,
            cavity_shells: output.cavity_shells,
            collapsed_chart_uses: output.collapsed_chart_uses,
            fitted_curves: output.fitted_curves,
            pcurveless_edges: output.pcurveless_edges,
            exchange_error_bound: output.exchange_bound * scale,
            geometric_tolerance: input.brep.accuracy.geometric * scale,
        })
        .collect::<Vec<_>>()
}
