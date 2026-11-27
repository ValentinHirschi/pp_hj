//! Exact mathematical inputs of the two-loop electroweak `g g > H g` amplitude.
//!
//! RustFlow authenticates these documents against digests compiled into it, so a file that
//! does not match the pinned RustFlow revision is rejected before any system is built.

use std::collections::BTreeMap;
use std::sync::Once;

use symbolica_amflow::gg_hg;

/// The documents RustFlow needs for the planar and non-planar systems, the map to the
/// physical integral families, the form-factor projections and the effective vertices.
const DOCUMENTS: &[(&str, &str)] = &[
    (
        "integral-systems.json",
        include_str!("../../../data/gg_hg/integral-systems.json"),
    ),
    (
        "physical-configurations.json",
        include_str!("../../../data/gg_hg/physical-configurations.json"),
    ),
    (
        "plugin-physical-map.json",
        include_str!("../../../data/gg_hg/plugin-physical-map.json"),
    ),
    (
        "generic-form-factors.json",
        include_str!("../../../data/gg_hg/generic-form-factors.json"),
    ),
    (
        "form-factor-vertices.json",
        include_str!("../../../data/gg_hg/form-factor-vertices.json"),
    ),
];

static INSTALL: Once = Once::new();

/// Make the embedded documents available to RustFlow. Idempotent and thread-safe.
///
/// # Panics
/// Panics if an embedded document does not match the digest compiled into RustFlow, which
/// means the `data/gg_hg` directory and the pinned RustFlow revision are out of step.
pub fn install() {
    INSTALL.call_once(|| {
        let documents: BTreeMap<String, String> = DOCUMENTS
            .iter()
            .map(|(name, text)| ((*name).to_owned(), (*text).to_owned()))
            .collect();
        gg_hg::data::install(documents)
            .expect("embedded gg_hg data does not match the pinned RustFlow revision");
    });
}

#[cfg(test)]
mod tests {
    use symbolica_amflow::gg_hg::{HiggsJetIntegralSystem, PluginFamilyKind};

    #[test]
    fn embedded_documents_build_both_systems() {
        super::install();
        for (kind, dimension) in [
            (PluginFamilyKind::Planar, 48),
            (PluginFamilyKind::Nonplanar, 61),
        ] {
            assert_eq!(kind.dimension(), dimension);
            let system = HiggsJetIntegralSystem::load(kind, "pp_hj").unwrap();
            assert!(!system.mathematical_fingerprint().is_empty());
        }
    }
}
