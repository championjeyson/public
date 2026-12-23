# Raster Vectorization Workflow — 20261223_v04

V04 is a graph-cleaning pipeline. It refines and simplifies branches, merges junction regions, replaces only attached branch endpoints with junction anchors, and saves the cleaned graph. Continuation matching, final line assembly, width/source sampling, and iterative graph improvement are not implemented in v04.

```mermaid
flowchart TD
    classDef output fill:#d5f2e8,stroke:#16785f,color:#103b30,stroke-width:2px
    classDef future fill:#f2f2f2,stroke:#777777,color:#555555,stroke-width:1.5px,stroke-dasharray:6 4

    IN["Input raster"]

    subgraph S1["Step 01 — Raster and mask preparation"]
        READ["Read raster, transform, CRS, NoData and valid pixels"]
        FG["Create foreground and valid-pixel masks"]
        CLEAN["Clean mask: remove small objects, fill holes, close edges"]
        S1O1["01.1 input clip"]
        S1O2["01.2 valid mask"]
        S1O3["01.3 foreground mask"]
        S1O4["01.4 cleaned mask"]

        IN --> READ --> FG --> CLEAN
        READ -.-> S1O1
        READ -.-> S1O2
        FG -.-> S1O3
        CLEAN -.-> S1O4
    end

    subgraph S2["Step 02 — Distance and skeleton extraction"]
        EDT["Euclidean distance transform to background"]
        WIDTH["Estimated width = 2 × distance map"]
        MEDIAL["Compute medial-axis skeleton"]
        BASE["Compute diagnostic skeletonize baseline"]
        S2O1["02.1 distance map"]
        S2O2["02.2 width map"]
        S2O3["02.3 medial axis"]
        S2O4["02.4 diagnostic skeleton"]

        CLEAN --> EDT --> WIDTH
        EDT -.-> S2O1
        WIDTH -.-> S2O2
        CLEAN --> MEDIAL --> S2O3
        CLEAN --> BASE --> S2O4
    end

    subgraph S3["Step 03 — Rough branches and branch cleanup"]
        SKAN["Split the medial axis into rough branches"]
        REFINE["Refine branch ridges within a one-pixel limit"]
        PRUNE["Remove short terminal and degenerate branches"]
        SIMPLIFY["Simplify retained branches"]
        MASKCHECK["Validate mask containment and outside fraction"]
        FALLBACK["Fallback to half tolerance, unsimplified, or pixel geometry"]
        S3O1["03.1 pixel branches"]
        S3O2["03.2 refined branch stages"]
        S3O3["03.3 mask-validated rough branches"]

        MEDIAL --> SKAN --> S3O1
        SKAN --> REFINE --> PRUNE --> SIMPLIFY --> MASKCHECK
        MASKCHECK -->|"passes"| S3O3
        MASKCHECK -->|"fails"| FALLBACK --> S3O3
        EDT -.-> REFINE
        CLEAN -.-> MASKCHECK
        REFINE -.-> S3O2
        FALLBACK -.-> S3O2
    end

    subgraph S4["Step 04 — Junction cleanup and endpoint snapping"]
        JPX["Detect junction pixels from skeleton neighbors"]
        JREGION["Create and merge nearby junction regions"]
        JCAND["Find contained candidate anchors near each junction centroid"]
        ROUTE["Route test incident endpoints through the analysis mask"]
        ANCHOR["Select a candidate accepted by all incident route tests"]
        REPLACE["Replace only the branch start/end coordinate with the anchor"]
        INVARIANT["Verify branch endpoint exactly equals the junction anchor"]
        S4O1["04.1 initial and merged junction regions"]
        S4O2["04.2 snapped endpoint audit"]
        S4O3["04.3 fitted junction anchors"]
        S4O4["04.4 final junction nodes and anchored branches"]

        MEDIAL --> JPX --> JREGION --> JCAND
        S3O3 --> ROUTE
        JCAND --> ROUTE --> ANCHOR --> REPLACE --> INVARIANT
        JREGION -.-> S4O1
        ROUTE -.-> S4O2
        ANCHOR -.-> S4O3
        INVARIANT -.-> S4O4
        CLEAN -.-> ROUTE
    end

    subgraph S5["Step 05 — Initial graph result"]
        GRAPH["Create initial refined branch and junction graph"]
        AUDIT["Check mask validity and endpoint-anchor invariants"]
        S5O1["05.1 initial refined branches"]
        S5O2["05.2 initial refined junction nodes"]

        INVARIANT --> GRAPH --> AUDIT
        AUDIT --> S5O1
        AUDIT --> S5O2
    end

    subgraph FUTURE["Excluded from v04"]
        ITER["Iterative junction refinement"]
        MATCH["Continuation matching"]
        ASSEMBLY["Final line assembly and final-line outputs"]

        S5O1 -.-> ITER
        ITER -.-> MATCH -.-> ASSEMBLY
    end

    subgraph S6["Step 06 — Diagnostics and graph audit"]
        PLOTS["Skeleton and junction diagnostics"]
        FINALSAVE["Anchored branch and junction GeoPackages"]

        S5O1 --> PLOTS
        S4O4 --> FINALSAVE
    end

    class S1O1,S1O2,S1O3,S1O4,S2O1,S2O2,S2O3,S2O4 output
    class S3O1,S3O2,S3O3,S4O1,S4O2,S4O3,S4O4 output
    class S5O1,S5O2 output
    class ITER,MATCH,ASSEMBLY future
```

## Main v04 principles

- The medial axis builds the initial rough branch geometry.
- Branch refinement, pruning, simplification, and mask fallback happen before junction snapping.
- Junction detection operates on the medial-axis skeleton.
- Nearby junction regions are merged only within the same mask component and subject to local route validity.
- Pixel routes are used for candidate validation and reachability only; they are not appended to or prepended to branch geometry.
- Each attached branch endpoint is moved by replacing only that endpoint coordinate with the selected junction anchor.
- Routed stair-steps and zig-zag route coordinates do not become part of the final branch geometry.
- Every branch endpoint assigned to a junction must exactly equal the junction anchor coordinate.
- Junction cleanup does not rebuild or replace the interior of the rough/refined branch geometry.
- If a whole branch or junction candidate fails mask-validity checks, the branch remains unanchored or the candidate is rejected.
- The original skeleton raster is retained as the initial graph reference.
- Continuation matching, final line assembly, width/source sampling, and iterative graph refinement are excluded from v04.

## V04 parameters

```text
ITERATIVE_JUNCTION_REFINEMENT = False
JUNCTION_REFINEMENT_MAX_ITERATIONS = 0
```

The active implementation includes:

- mask cleaning and validation;
- initial branch extraction and refinement;
- short-terminal and degenerate-branch pruning;
- branch simplification and mask fallback;
- junction candidate detection and merging;
- route-only candidate validation;
- endpoint-only junction snapping;
- exact endpoint-anchor invariant validation;
- cleaned branch and junction graph outputs.
