use super::body::BodyEmission;
use super::entities::{placement, refs};
use super::product::emit_products;
use crate::brep::{BrepEnvelope, Frame3};
use crate::exchange::part21::{sanitize_string_literal, Part21Writer};
use crate::exchange::unit::Scale;

#[derive(Clone, Copy, Debug)]
pub struct StepPart<'a> {
    pub name: &'a str,
    pub brep: &'a BrepEnvelope,
}

#[derive(Clone, Copy, Debug)]
pub struct StepInstance<'a> {
    pub name: &'a str,
    pub part: usize,
    pub placement: Frame3,
}

pub(super) struct AssemblyInput<'a> {
    pub(super) name: &'a str,
    pub(super) parts: &'a [StepPart<'a>],
    pub(super) instances: &'a [StepInstance<'a>],
}

struct PartShape {
    origin: usize,
    representation: usize,
}

fn emit_part_shapes(
    writer: &mut Part21Writer,
    bodies: &[BodyEmission],
    context: usize,
    scale: Scale,
) -> Vec<PartShape> {
    bodies
        .iter()
        .map(|body| {
            let origin = placement(writer, Frame3::IDENTITY, scale);
            let representation = writer.add_entity(format!(
                "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{origin},{}),#{context})",
                refs(&body.solids)
            ));
            PartShape {
                origin,
                representation,
            }
        })
        .collect()
}

pub(super) fn emit_assembly(
    writer: &mut Part21Writer,
    assembly: &AssemblyInput<'_>,
    bodies: &[BodyEmission],
    context: usize,
    scale: Scale,
) {
    let parts = emit_part_shapes(writer, bodies, context, scale);
    let mut items = vec![placement(writer, Frame3::IDENTITY, scale)];
    items.extend(
        assembly
            .instances
            .iter()
            .map(|instance| placement(writer, instance.placement, scale)),
    );
    let representation = writer.add_entity(format!(
        "SHAPE_REPRESENTATION('',({}),#{context})",
        refs(&items)
    ));
    let mut names = assembly
        .parts
        .iter()
        .map(|part| part.name)
        .collect::<Vec<_>>();
    names.push(assembly.name);
    let mut representations = parts
        .iter()
        .map(|part| part.representation)
        .collect::<Vec<_>>();
    representations.push(representation);
    let definitions = emit_products(writer, &names, &representations);
    let parent = definitions[parts.len()];
    for (instance, item) in assembly.instances.iter().zip(&items[1..]) {
        let part = &parts[instance.part];
        let transformation = writer.add_entity(format!(
            "ITEM_DEFINED_TRANSFORMATION('','',#{},#{item})",
            part.origin
        ));
        let relationship = writer.add_entity(format!(
            "(REPRESENTATION_RELATIONSHIP('','',#{},#{representation}) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{transformation}) SHAPE_REPRESENTATION_RELATIONSHIP())",
            part.representation
        ));
        let name = sanitize_string_literal(instance.name);
        let usage = writer.add_entity(format!(
            "NEXT_ASSEMBLY_USAGE_OCCURRENCE('{name}','{name}','',#{parent},#{},$)",
            definitions[instance.part]
        ));
        let shape = writer.add_entity(format!("PRODUCT_DEFINITION_SHAPE('','',#{usage})"));
        writer.add_entity(format!(
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{relationship},#{shape})"
        ));
    }
}
