# AGaVE2

## Acknowledgements and Original Repository

This repository is a modified version of
[AGaVE](https://github.com/GerardoCendejas/AGaVE),
originally developed by **Gerardo Cendejas Mendoza**.

## Current Modifications

At this stage, the main modifications concern the
**host-mapping and filtering stages** of the original workflow.

- Support for the diploid **T2T-HG002 v1.2** human
  reference genome.
- Sequential host alignment using **STAR, HISAT2,
  and Minimap2**.
- Introduction of `filter_human.py` to remove confidently
  human-mapped read pairs while retaining unmapped,
  partially mapped, and potentially chimeric reads.
- Configurable filtering thresholds:
  - Minimum alignment coverage: 95%.
  - Minimum sequence identity: 95%.
  - Maximum tolerated unaligned segment: 15 bp.
- Support for multi-part Minimap2 indexes to accommodate
  limited computational resources.


## Workflow Overview

```mermaid
flowchart TD
    A[Paired-end RNA-seq reads] --> B[Trimmomatic]

    subgraph M["Modified host-filtering workflow"]
        C[STAR] --> D[Filter human read pairs]
        D --> E[HISAT2]
        E --> F[Filter human read pairs]
        F --> G[Minimap2 - splice:sr]
        G --> H[Filter human read pairs]

        REF[(T2T-HG002 v1.2)] --> C
        REF --> E
        REF --> G
    end

    B --> C
    H --> I[Retained candidate reads]

    subgraph O["Original AGaVE downstream workflow"]
        J[De novo assembly - rnaSPAdes]
        J --> K[Contig annotation - Prokka]
        K --> L[Viral mapping - Minimap2]
        K --> P[Human mapping - Minimap2]
        VDB[(RVDB)] --> L
        L --> N[Viral detection]
        N --> Q[Viral genome mapping reports]
        N --> R[Visualization]
        N --> S[Integration analysis]
        P --> S
        S --> T[Integration reports and plots]
    end

    I --> J

    classDef modified fill:#DCEBFF,stroke:#2563EB,color:#172554
    classDef original fill:#F1F5F9,stroke:#64748B,color:#1E293B
    classDef database fill:#DCFCE7,stroke:#16A34A,color:#14532D

    class C,D,E,F,G,H,I modified
    class A,B,J,K,L,P,N,Q,R,S,T original
    class REF,VDB database

    style M fill:#EFF6FF,stroke:#2563EB,color:#172554
    style O fill:#F8FAFC,stroke:#94A3B8,color:#1E293B
```

The blue section represents the modified host-mapping and filtering workflow. The remaining stages are largely inherited from the original AGaVE pipeline developed by Gerardo Cendejas Mendoza.
