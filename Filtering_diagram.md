
# Pocillopora acuta — ezRAD SNP Filtering Workflow

Trial labels describe analytical history, not final dataset selection. T02 branches from the shared MAC-filtered dataset; T05 branches from the 258-sample dataset before site completeness filtering. MAF branches also differ in FHET thresholds. Sample ID corrections are in progress.

```mermaid
flowchart TD

    RAW["00 — Raw FreeBayes variants<br/>24,037,651 sites | 263 samples"]
    BC["01 — Initial BCFtools<br/>17,907,986 SNPs"]
    VC["02 — Initial VCFtools<br/>8,933,146 SNPs"]
    IND["03 — Individual missingness assessment"]
    REM["03 — Remove 5 samples<br/>258 samples retained"]
    SITE["T01 — 04 Site completeness ≥70%<br/>1,334,122 SNPs"]
    MAC["05 — Global MAC ≥2<br/>1,332,396 SNPs"]
    DEP["06 — Mean site depth assessment<br/>No additional filtering"]
    SPLIT{"T02 — 07 Global MAF"}

    RAW --> BC --> VC --> IND --> REM --> SITE --> MAC --> DEP --> SPLIT

    IND -.-> OLD263["✕ Original approach<br/>Retain all 263 samples"]
    OLD263 -.-> OLD_SITE["✕ Original completeness assessment<br/>95%: 41,854<br/>90%: 119,552<br/>80%: 613,206<br/>70%: 1,256,391<br/>50%: 2,388,252"]
    OLD_SITE -.-> REM

    DEP -.-> OLDMAF
    DEP -.-> MINDEP["✕ Additional minimum mean depth filter<br/>Not applied"]

    OLDMAF["T01 endpoint — MAF 0.01<br/>879,199 SNPs; trial stopped here"]

    SPLIT --> M5["MAF ≥0.05<br/>536,457 SNPs"]
    SPLIT --> M1["MAF ≥0.01<br/>879,199 SNPs"]

    M5 --> D5["08 — Maximum mean depth ≤500<br/>536,448 SNPs"]
    M1 --> D1["08 — Maximum mean depth ≤500<br/>879,186 SNPs"]

    D5 --> B5["09 — Single-base REF and ALT<br/>501,299 SNPs"]
    D1 --> B1["09 — Single-base REF and ALT<br/>839,809 SNPs"]

    B1 -.-> OLDAB["✕ Original AB lower threshold 0.25<br/>628,402 SNPs"]
    OLDAB -.-> OLDMQ["✕ Mapping quality following AB 0.25<br/>595,806 SNPs"]

    B5 --> AB5["10 — Revised AB lower threshold 0.30<br/>383,123 SNPs"]
    B1 --> AB1["10 — Revised AB lower threshold 0.30<br/>564,119 SNPs"]

    OLDAB -.-> AB1

    AB5 --> MQ5["11 — Mapping quality filtering<br/>368,523 SNPs"]
    AB1 --> MQ1["11 — Mapping quality filtering<br/>541,524 SNPs"]

    MQ5 --> H5["12 — FHET ≤0.70<br/>356,144 SNPs"]
    MQ1 --> H1["12 — FHET ≤0.75<br/>535,004 SNPs"]

    MQ5 -.-> HWE["✕ HWE significance filtering<br/>Not applied"]
    MQ1 -.-> HWE

    H5 --> T5["13 — Physical thinning ≥1000 bp<br/>68,038 SNPs | 258 samples"]
    H1 --> T1["13 — Physical thinning ≥1000 bp<br/>72,291 SNPs | 258 samples"]

    H5 -.-> U5["Unthinned MAF 0.05 dataset<br/>Preserved"]
    H1 -.-> U1["Unthinned MAF 0.01 dataset<br/>Preserved"]

    T5 --> I565["14 — Individual missingness ≤65%<br/>68,038 SNPs | 246 samples"]
    T5 --> I550["14 — Individual missingness ≤50%<br/>68,038 SNPs | 237 samples"]

    T1 --> I165["14 — Individual missingness ≤65%<br/>72,291 SNPs | 246 samples"]
    T1 --> I150["14 — Individual missingness ≤50%<br/>72,291 SNPs | 236 samples"]

    I565 --> REVIEW["T03 — Dataset comparison<br/>Final selection pending"]
    I550 --> REVIEW
    I165 --> REVIEW
    I150 --> REVIEW

    REVIEW -.-> TR["T03 — IBS neighbor-joining trees<br/>✕ TR clustering unsatisfactory"]

    TR --> KING["T04 — KING kinship assessment<br/>✕ TR clustering unsatisfactory"]
    KING -.-> S875
    REM --> S875["T05 — 04 Site completeness ≥87.5%<br/>240,001 SNPs | 258 samples"]
    S875 --> MAC875["05 — MAC ≥2<br/>239,616 SNPs"]
    MAC875 -.-> NEXT875["06–14 pending<br/>MAF001; AB030; FHET075; THIN1000 planned"]
    NEXT875 -.-> RECHECK["Reassess sample-dependent filters<br/>MAC, MAF and site completeness"]

    RECHECK -.-> FINALQC["Final dataset quality assessment"]
    FINALQC -.-> SPECIES["Species identification"]
    SPECIES -.-> POP["Population genomics"]
    SPECIES -.-> GEA["Genotype-environment associations"]

    classDef shared fill:#e5effc,stroke:#4777b2,color:#173b67
    classDef maf005 fill:#e4f3e8,stroke:#3d8655,color:#225034
    classDef maf001 fill:#e9e6fa,stroke:#7863b2,color:#3c306b
    classDef rejected fill:#fde8e8,stroke:#b91c1c,color:#991b1b,stroke-width:2px,stroke-dasharray:5 3
    classDef alternative fill:#fff0d8,stroke:#bd873e,color:#6d481a
    classDef pending fill:#f2f2f2,stroke:#888,color:#444,stroke-dasharray:5 3

    class RAW,BC,VC,IND,REM,SITE,MAC,DEP,SPLIT shared
    class M5,D5,B5,AB5,MQ5,H5,T5 maf005
    class M1,D1,B1,AB1,MQ1,H1,T1 maf001
    class OLD263,OLD_SITE,MINDEP,OLDAB,OLDMQ,HWE,TR,KING rejected
    class OLDMAF alternative
    class S875,MAC875 maf001
    class NEXT875 pending
    class U5,U1,I565,I550,I165,I150 alternative
    class REVIEW,RECHECK,FINALQC,SPECIES,POP,GEA pending
```

