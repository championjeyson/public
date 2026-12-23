# Raster Vectorization Workflow — 20261223_v03

This flowchart summarizes [dev_post_processing_20261223_v03.ipynb](dev_post_processing_20261223_v03.ipynb). Major step numbers remain stable when outputs are added or removed within a step.

Teal nodes represent numbered files saved and verified as their processing stage completes. Arrows show processing dependencies, not a separate saving step.

```mermaid
flowchart TD
    classDef output fill:#d5f2e8,stroke:#16785f,color:#103b30,stroke-width:2px
    IN["Input raster<br/>from Azure container<br/>optional selected window"]

    subgraph S1["Step 01 — Raster and mask preparation"]
        S1A["Read raster clip, transform, CRS, NoData and valid mask"]
        S1B["Select foreground by class or probability threshold"]
        S1C["Clean mask: remove small objects, fill holes, binary closing"]
        S1O1["step_01_output_01_input_clip"]
        S1O2["step_01_output_02_valid_mask"]
        S1O3["step_01_output_03_foreground_mask"]
        S1O4["step_01_output_04_cleaned_mask"]
        IN --> S1A
        S1A --> S1B --> S1C
        S1A -.-> S1O1
        S1A -.-> S1O2
        S1B -.-> S1O3
        S1C -.-> S1O4
    end

    S1C --> CONSTRAINT{"CONSTRAINT_MASK"}
    S1O3 -.-> CONSTRAINT
    CONSTRAINT -->|"cleaned"| AM1["analysis_mask = cleaned"]
    CONSTRAINT -->|"cleaned AND foreground"| AM2["analysis_mask = cleaned AND foreground"]

    subgraph S2["Step 02 — Distance and skeleton extraction"]
        EDT["Euclidean Distance Transform: scipy distance_transform_edt"]
        DMAP["distance_map"]
        WMAP["width_map = 2 × distance_map"]
        BASE["Diagnostic morphology: skimage skeletonize"]
        MEDIAL["Primary centerline: skimage medial_axis, return_distance=False"]
        S2O1["step_02_output_01_distance_transform"]
        S2O2["step_02_output_02_width_map"]
        S2O3["step_02_output_03_skeletonize_baseline"]
        S2O4["step_02_output_04_medial_axis"]
        AM1 --> EDT
        AM2 --> EDT
        EDT --> DMAP --> WMAP
        AM1 -.-> BASE
        AM2 -.-> BASE
        AM1 -.-> MEDIAL
        AM2 -.-> MEDIAL
        DMAP -.-> S2O1
        WMAP -.-> S2O2
        BASE -.-> S2O3
        MEDIAL -.-> S2O4
    end

    subgraph S3["Step 03 — SKAN branch extraction and refinement"]
        SKAN["SKAN graph construction and summarize"]
        S3O1["step_03_output_01_skan_branch_summary"]
        S3O2["step_03_output_02_pixel_centerline_branches"]
        REFINE["Subpixel EDT-normal refinement; max shift = 1 pixel"]
        PRUNE["Remove short terminal branches; minimum = 2 pixels"]
        SMOOTH["Douglas-Peucker smoothing; tolerance = 1 pixel"]
        FALLBACK["Mask tolerance: at most 10% outside and within 1 pixel"]
        S3O3["step_03_output_03_refined_branches_before_pruning"]
        S3O4["step_03_output_04_removed_short_terminal_branches"]
        S3O5["step_03_output_05_refined_branches_after_pruning"]
        S3O6["step_03_output_06_simplified_refined_branches"]
        S3O7["step_03_output_07_mask_reverted_pixel_branches"]
        S3O8["step_03_output_08_mask_validated_unanchored_branches"]
        MEDIAL -.-> SKAN
        SKAN --> S3O1
        SKAN --> S3O2
        S3O2 --> REFINE --> S3O3
        S3O3 --> PRUNE
        PRUNE --> S3O4
        PRUNE --> S3O5 --> SMOOTH
        SMOOTH --> S3O6 --> FALLBACK
        FALLBACK -.-> S3O7
        FALLBACK --> S3O8
        DMAP -.-> REFINE
        AM1 -.-> FALLBACK
        AM2 -.-> FALLBACK
    end

    subgraph S4["Step 04 — Junction evolution and anchoring"]
        JPIX["Detect skeleton pixels with >= 3 neighbors"]
        JL["Label initial junction regions"]
        JM["Merge within 5 pixels if locally connected"]
        SNAP["Associate endpoints within 3 pixels"]
        FIT["Least-squares fitted anchor"]
        ROUTE["Route endpoints through the constraint mask"]
        S4O1["step_04_output_01_junction_pixels"]
        S4O2["step_04_output_02_initial_junction_regions"]
        S4O3["step_04_output_03_merged_junction_regions"]
        S4O4["step_04_output_04_initial_junction_centers"]
        S4O5["step_04_output_05_snapped_branch_endpoints"]
        S4O6["step_04_output_06_fitted_junction_anchors"]
        S4O7["step_04_output_07_junction_nodes"]
        S4O8["step_04_output_08_junction_anchored_branches"]
        MEDIAL -.-> JPIX
        JPIX --> JL
        JPIX --> S4O1
        JL --> S4O2
        JL --> S4O4
        JL --> JM --> S4O3
        S3O8 --> SNAP --> S4O5
        SNAP --> FIT
        JM -.-> FIT
        FIT --> S4O6
        JM --> S4O7
        FIT --> ROUTE --> S4O8
        DMAP -.-> FIT
        AM1 -.-> ROUTE
        AM2 -.-> ROUTE
    end

    subgraph S5["Step 05 — Junction refinement and continuation matching"]
        INTERNAL["Identify branches internal to a merged junction"]
        ARMS["Create active incident junction arms"]
        JR{"Iterative junction refinement?"}
        RADIUS["Search radius = median junction-region width / 2 by default"]
        MOVE["Move at most 1 pixel per iteration; retain original anchor"]
        SCORE["Score candidates: pair count, then mean angle, then displacement"]
        LOCK["Lock accepted continuation pairs; do not break them"]
        SMOOTH2["Half-tolerance smoothing after snapped repositioning"]
        LOCAL["Local tangent: 3-pixel sample"]
        OVERALL["Overall tangent: 0.5-pixel inset"]
        MATCH{"Deviation within 25 degrees?"}
        S5O1["step_05_output_01_internal_connector_branches"]
        S5O2["step_05_output_02_active_junction_arms"]
        S5O3["step_05_output_03_continuation_pair_candidates"]
        S5O4["step_05_output_04_inferred_through_lines"]
        S5O5["step_05_output_05_junction_refinement_history"]
        S4O8 --> JR
        JR -->|"yes"| RADIUS --> MOVE --> SCORE --> LOCK --> SMOOTH2
        JR -->|"no"| ARMS
        SMOOTH2 --> ARMS
        LOCK -.-> S5O5
        WMAP -.-> RADIUS
        ARMS --> INTERNAL --> S5O1
        ARMS --> LOCAL
        ARMS --> OVERALL
        LOCAL --> MATCH
        OVERALL --> MATCH
        MATCH -->|"yes"| S5O3
        MATCH -->|"yes"| S5O4
        MATCH -->|"no"| UNPAIRED["Unpaired arms"]
    end

    subgraph S6["Step 06 — Final graph assembly and statistics"]
        TRANS["Create transition_lookup between matched branch endpoints"]
        TRACE["Trace branches into complete lines; consume each branch once"]
        SAMPLE["Sample width_map and original raster at one-pixel spacing"]
        S6O1["step_06_output_01_complete_assembled_lines"]
        S6O2["step_06_output_02_complete_line_width_class_stats"]
        S5O4 --> TRANS
        S4O8 --> TRACE
        TRANS --> TRACE --> S6O1
        S6O1 --> SAMPLE
        DMAP -.-> SAMPLE
        WMAP -.-> SAMPLE
        SAMPLE --> S6O2
    end

    subgraph S7["Step 07 — Diagnostics and plots"]
        S7O1["step_07_output_01_centerline_method_comparison"]
        S7O2["step_07_output_02_junction_example"]
        S7O3["step_07_output_03_final_assembled_network_map"]
        S7O4["step_07_output_04_junction_assembled_lines"]
        S2O3 -.-> S7O1
        S2O4 -.-> S7O1
        S3O8 -.-> S7O2
        S4O8 -.-> S7O2
        S5O4 -.-> S7O2
        S6O1 --> S7O3
        S6O2 -.-> S7O3
        S6O1 -.-> S7O4
        S4O8 -.-> S7O4
    end

    class S1O1,S1O2,S1O3,S1O4,S2O1,S2O2,S2O3,S2O4 output
    class S3O1,S3O2,S3O3,S3O4,S3O5,S3O6,S3O7,S3O8 output
    class S4O1,S4O2,S4O3,S4O4,S4O5,S4O6,S4O7,S4O8 output
    class S5O1,S5O2,S5O3,S5O4,S5O5,S6O1,S6O2,S7O1,S7O2,S7O3,S7O4 output
```

## Filename convention

```text
step_<major-step>_output_<output-within-step>_<description>_<window>_<20261223_v03>.<ext>
```

Example:

```text
step_03_output_08_mask_validated_unanchored_branches_r0_c0_h2048_w2048_20261223_v03.gpkg
```

Adding or removing an output changes only `output_<n>` inside the same major step. It does not renumber the major step or the outputs belonging to another step.

Each completed output is uploaded to the configured Azure output directory and checked before processing continues. With `OVERWRITE_OUTPUTS = True`, files from an earlier run can remain when a later run stops early; use a new `PROCESS_TAG` to distinguish runs.

## Method notes

- **Step 01:** threshold and cleanup use the configured class/probability and pixel-based mask settings.
- **Step 02:** `distance_transform_edt` supplies the full distance and width rasters; `medial_axis` supplies the primary skeleton; `skeletonize` supplies a diagnostic baseline only.
- **Step 03:** SKAN converts the skeleton to branches. EDT-normal subpixel refinement is limited to 1 pixel, short terminal branches are removed at 2 pixels, and Shapely Douglas-Peucker simplification uses 1 pixel. A candidate is accepted when at most 10% of its length lies outside the analysis mask and every point is within 1 pixel of it.
- **Step 04:** Junction pixels are detected in the medial-axis skeleton, merged within 5 pixels, associated endpoints snap within 3 pixels, optional least-squares fitting anchors the junction, and endpoints are routed through the original mask.
- **Step 05:** Iterative refinement uses the median width in the merged junction region to define a default search radius. The radius is half of the median width by default, with a one-pixel minimum. Each iteration moves at most one pixel, candidates remain inside the analysis mask, and the original anchor defines the maximum radius. Candidate score prioritizes continuation-pair count, then mean alignment deviation, then displacement. Accepted pairs are locked for subsequent iterations. Repositioned branches receive half-tolerance smoothing and must remain mask-valid. Local and overall arm directions are compared at 25 degrees or less.
- **Step 06:** `transition_lookup` connects matched endpoints, and final lines trace through the graph while consuming each eligible branch once. Continuations and final lines must also satisfy the mask tolerance.
- **Step 07:** Four plots compare methods, inspect a junction before and after assembly, and render the final assembled network.
