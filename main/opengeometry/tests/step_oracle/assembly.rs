use opengeometry::brep::{Accuracy, BrepEnvelope, Frame3, GeometryError};
use opengeometry::exchange::{export_step_assembly_in, StepInstance, StepPart};
use opengeometry::primitives;
use opengeometry_test_support::part21::Document;

fn box_part(id: &str, size: [f64; 3]) -> BrepEnvelope {
    primitives::cuboid(id.into(), Frame3::IDENTITY, size, Accuracy::STANDARD).unwrap()
}

fn raised(z: f64) -> Frame3 {
    Frame3::from_axis([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]).unwrap()
}

#[test]
fn assembly_writes_each_part_once_and_one_usage_per_instance() {
    let plate = box_part("plate", [1.0, 0.5, 0.1]);
    let post = box_part("post", [0.2, 0.2, 2.0]);
    let parts = [
        StepPart {
            name: "plate",
            brep: &plate,
        },
        StepPart {
            name: "post",
            brep: &post,
        },
    ];
    let instances = [
        StepInstance {
            name: "plate:1",
            part: 0,
            placement: Frame3::IDENTITY,
        },
        StepInstance {
            name: "plate:2",
            part: 0,
            placement: raised(2.0),
        },
        StepInstance {
            name: "post:1",
            part: 1,
            placement: raised(0.1),
        },
    ];
    let (text, report) =
        export_step_assembly_in("frame", &parts, &instances, "metre", "metre").unwrap();
    let document = Document::parse(&text).unwrap();
    assert_eq!(document.count("MANIFOLD_SOLID_BREP"), 2);
    assert_eq!(document.count("PRODUCT"), 3);
    assert_eq!(document.count("NEXT_ASSEMBLY_USAGE_OCCURRENCE"), 3);
    assert_eq!(document.count("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION"), 3);
    assert_eq!(report.products, 3);
    assert_eq!(report.solids, 2);
    assert_eq!(
        document.product_names().unwrap(),
        ["'plate'", "'post'", "'frame'"]
    );
    assert!(text.contains("NEXT_ASSEMBLY_USAGE_OCCURRENCE('plate:2','plate:2',"));
}

#[test]
fn assembly_rejects_an_instance_of_a_missing_part() {
    let plate = box_part("plate", [1.0, 0.5, 0.1]);
    let parts = [StepPart {
        name: "plate",
        brep: &plate,
    }];
    let instances = [StepInstance {
        name: "ghost",
        part: 1,
        placement: Frame3::IDENTITY,
    }];
    assert!(matches!(
        export_step_assembly_in("frame", &parts, &instances, "metre", "metre"),
        Err(GeometryError::InvalidGeometry(_))
    ));
}
