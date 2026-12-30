# Source compatibility and evidence lineage

The public repository uses descriptive analytical module names. The original source exports, fixed sample IDs, analytical zone IDs, stored raster band names and archived machine-readable evidence tables retain their existing identities. Their values and checksums are not rewritten for branding. This allows the archived inputs and independent audit records to remain traceable.

The core replay accepts the original six export files listed in [input_manifest.json](../config/input_manifest.json), and writes descriptive output filenames. Earth Engine export prefixes that are required for matching those original files are intentionally retained. The default Drive folder is Mine_Landscape_Intelligence. The comparator accepts both the original archive layout and the descriptive module layout.

The figures were redrawn from archived analysis data using the corresponding plotting scripts; no new satellite observations or field validation were introduced. The historical replay comparison is evidence from the prior audit, not a claim that the full renamed package has been replayed from source exports.

For a new release, confirm licensing and third-party redistribution permissions before publication.
