## [2.7.0](https://github.com/GMOD/domains2genome/compare/v2.6.0...v2.7.0) (2026-12-26)

### Chores

- The nested pairs name their Pfam release, and the script stops on an empty list ([e0b1cbf](https://github.com/GMOD/domains2genome/commit/e0b1cbff8abff8aba7797d2407c6384993326c6d))

### Features

- Keep a HMMER domain Pfam lists as nested in the one around it ([9a8d116](https://github.com/GMOD/domains2genome/commit/9a8d116a7993b8dee60033b8c83a53679039c611))

## [2.6.0](https://github.com/GMOD/domains2genome/compare/v2.5.0...v2.6.0) (2026-12-26)

### Documentation

- The JBrowse GFF3 link states its rows and marks ([76b2700](https://github.com/GMOD/domains2genome/commit/76b270001d01993c5cc2471dcc73cb4907fd1ba7))
- ProteinStart and proteinEnd are the alignment's for HMMER calls only ([2baa54b](https://github.com/GMOD/domains2genome/commit/2baa54bea355e19363e06e7b059d593d73c4059f))

### Features

- Place HMMER domains by their alignment, not their envelope ([3e50f31](https://github.com/GMOD/domains2genome/commit/3e50f318c0cc74672ce63d70357c74014efc0306))

## [2.5.0](https://github.com/GMOD/domains2genome/compare/v2.4.0...v2.5.0) (2026-12-26)

### Bug Fixes

- Hmmsearch rows no longer take the protein's FASTA header as the domain description ([8d0d507](https://github.com/GMOD/domains2genome/commit/8d0d507f30aaacf93dc2a5c3317e1c07451f0199))
- Overlapping HMMER hits tied on E-value keep the same winner whatever the input order ([55b9ca6](https://github.com/GMOD/domains2genome/commit/55b9ca69aea8d1e6599a9eda442d0d1d074f267b))
- A protein named two ways is placed once and filtered as one protein ([abfa90d](https://github.com/GMOD/domains2genome/commit/abfa90de059ed16dc6849a1637944d9064f907f9))
- A calls file with no readable call names the formats; --help goes to stdout; an empty --source keeps every analysis ([0523db5](https://github.com/GMOD/domains2genome/commit/0523db5d444e11a3120c7a22c79e714571fb42c7))
- Engines asks for Node 20, which Array.prototype.toSorted needs ([e71c8af](https://github.com/GMOD/domains2genome/commit/e71c8af1f9034c3147241bd8773e3a315228792a))

### Chores

- Drop persisted checkout credentials and the publish job's cache ([86a1ed0](https://github.com/GMOD/domains2genome/commit/86a1ed0e8c5c4f826eb2e2b478df647cb2daeb56))

### Documentation

- Tighten the README, and say hmmsearch output reads too ([fcfddc6](https://github.com/GMOD/domains2genome/commit/fcfddc6480bfe376f43dfe99fc2fd9af1b39a97a))
- Lead the README with command-line usage, compare BED12 with GFF3, and move library use to docs/library.md ([c8ee315](https://github.com/GMOD/domains2genome/commit/c8ee315dab426bd32284958f840e58fa7523b59b))
- Show the honey bee vav figure from JBrowse 2, with links to the live view and the tutorial ([7a223db](https://github.com/GMOD/domains2genome/commit/7a223db4b3f0286c1c9112f458a4642b7d50de11))
- How to load the domains in JBrowse 1, tested on 1.17 ([ee786ed](https://github.com/GMOD/domains2genome/commit/ee786ed0f22376e53678d8fc181606672ba9fad6))
- A minimal README with a screenshot of each output, and the rest in docs/ ([aa7d4e3](https://github.com/GMOD/domains2genome/commit/aa7d4e3ac29bce5c5a52f99bfce85b4c5250fa3d))

### Features

- --gff3 names each mRNA's gene in a gene attribute ([68cfe25](https://github.com/GMOD/domains2genome/commit/68cfe2534d66545c1b155e8a9a208722574c76bd))

### Other Changes

- Bump deps, drop unused dev deps and stale ignores ([5cc7011](https://github.com/GMOD/domains2genome/commit/5cc70110e6277c80ea86641329892af1e89be20d))
- Place domains on a GFF3 CDS that has no Parent ([66dc3d9](https://github.com/GMOD/domains2genome/commit/66dc3d927f6169c682a210c9ea97fcaf5f05d1b1))
- Place a call on every locus its protein name stands for ([43c945d](https://github.com/GMOD/domains2genome/commit/43c945d918c2215a2540f39dd8e6813e6e0555bf))

### Refactoring

- Name the GFF3 reader parseGff3Row, apart from the writer, and default the writer's empty columns ([41e6beb](https://github.com/GMOD/domains2genome/commit/41e6beb72d7ff97a2a5cadd1a0e2d7b920af4b8e))

## [2.4.0](https://github.com/GMOD/domains2genome/compare/v2.3.0...v2.4.0) (2026-11-02)

### Features

- --gff3 writes each coding transcript with its domains as children ([b4596c7](https://github.com/GMOD/domains2genome/commit/b4596c774c8c1bfe66eaf3effa663e1fa1fa5ee0))

### Other Changes

- JBrowse's tutorial runs domains2genome with npx; the CLI command is gone ([92bb7c7](https://github.com/GMOD/domains2genome/commit/92bb7c78579a22042df67a94d263c77e4f770446))
- A mistyped flag, an unwritable --out or a missing .gz input prints one Error line ([48add69](https://github.com/GMOD/domains2genome/commit/48add69735d8f29608f5747bea2ecb2173bc6362))
- An ID as written beats another transcript's ID with its version dropped ([968bde2](https://github.com/GMOD/domains2genome/commit/968bde20623c79c1ca619f08134752fd8de6d87e))
- Preversion builds before it tests, as CI does ([4b765bd](https://github.com/GMOD/domains2genome/commit/4b765bd40246db730679cfa5cb022334096a7cee))

## [2.3.0](https://github.com/GMOD/domains2genome/compare/v2.2.0...v2.3.0) (2026-10-26)

### Other Changes

- Read GFF3 through gff-nostream, the parser JBrowse reads gene tracks with ([68fef57](https://github.com/GMOD/domains2genome/commit/68fef5756cdc13acc6879e4d7f28afe9b60f5eea))

## [2.2.0](https://github.com/GMOD/domains2genome/compare/v2.1.0...v2.2.0) (2026-10-26)

### Other Changes

- The transcript column is the Name a gene track labels the transcript with ([1981070](https://github.com/GMOD/domains2genome/commit/19810702dd6e1d62cf4af51b391b90584f0283d3))
- A bare % stays as written, and a Name another transcript writes as its ID falls back ([daa46b1](https://github.com/GMOD/domains2genome/commit/daa46b1eb89921e44dd39a44904a48498d004390))

## [2.1.0](https://github.com/GMOD/domains2genome/compare/v2.0.2...v2.1.0) (2026-10-24)

### Other Changes

- A --source matching no call names the sources the calls come from ([b372efa](https://github.com/GMOD/domains2genome/commit/b372efa5f9a4c567b864fd5b0c46f7a6516a0211))
- Supports Node 18.3, where parseArgs arrived, as @jbrowse/cli does ([718e305](https://github.com/GMOD/domains2genome/commit/718e3058565d636631ffd69cb470082fb65c1621))

## [2.0.2](https://github.com/GMOD/domains2genome/compare/v2.0.1...v2.0.2) (2026-10-24)

### Other Changes

- README runs InterProScan 6 for GFF3, whose names label a gene track ([4e88e84](https://github.com/GMOD/domains2genome/commit/4e88e843d854e8f03afc408c9d5f93c1454293f4))

## [2.0.1](https://github.com/GMOD/domains2genome/compare/v2.0.0...v2.0.1) (2026-10-24)

### Other Changes

- Update dependencies to latest ([4fe0611](https://github.com/GMOD/domains2genome/commit/4fe0611faa22c07cc59f713b760730497dd0fd61))
- Rows that start together sort by the whole line ([7ffa213](https://github.com/GMOD/domains2genome/commit/7ffa21383646b32be5f1f2e8eb3de1076eed2067))
- README walks from a genome to its domains through InterProScan or hmmscan ([3848939](https://github.com/GMOD/domains2genome/commit/3848939f9a770ccdc085e203c4799f03897ec3fb))

## [2.0.0](https://github.com/GMOD/domains2genome/compare/v1.0.3...v2.0.0) (2026-10-24)

### Other Changes

- Place InterProScan and HMMER calls as BED12, shared with jbrowse make-protein-features ([4ea9a98](https://github.com/GMOD/domains2genome/commit/4ea9a98b2d8146e74e2f088dd7896cab700fe620))
- Rename to domains2genome ([1d52fe7](https://github.com/GMOD/domains2genome/commit/1d52fe73faed2e49c0a66818b8179ed834031ea0))
- Point the repository links at GMOD/domains2genome ([40a9dbd](https://github.com/GMOD/domains2genome/commit/40a9dbdef83fe4f98e26e91580e6bed2ad12e283))

