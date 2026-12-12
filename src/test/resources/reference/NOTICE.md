# Reference VCF files: origin and licence

The VCF files below this folder are test fixtures written by others. They are used by `VCFReferenceFilesTest` and `VCFReferenceValuesTest`, which read each of them through the public API of VCF4J. They are **not part of VCF4J's own source** and are not covered by the licence header of the Java files; each file stays under the licence of its origin, given here.

**All files are unmodified.** Every file is a byte-for-byte copy of the file at the commit named below, verified by SHA-256 against the fetched clone. This includes the line endings (the sv44.vcf file has CRLF line ends, the others LF). A `.gitattributes` in this folder (`*.vcf -text`) keeps git from converting line endings on add or checkout. Do not reformat, rename or edit them; to change a case, add a file.

The layout is `<origin>/<version>/<file>`. The `<version>` is the folder the file has at its origin (`v4.1` to `v4.5`), which is **not always the version the file declares**: `passed_ploidy_000.vcf` and `passed_ploidy_001.vcf` say `##fileformat=VCFv4.1` in the folders `v4.2`, `v4.3`, `v4.4` and `v4.5` too. `VCFReferenceFilesTest` pins that.

## vcf-validator (EMBL-EBI)

| | |
|---|---|
| Repository | https://github.com/EBIvariation/vcf-validator |
| Path | `test/input_files/v4.1` to `test/input_files/v4.5`, the folders `passed/` and `evidence/passed/` |
| Commit fetched | `c010ae30a4c60ee4c6f3269ecaef35b818f5b4de` (2026-12-03, merge of pull request #288) |
| Licence | Apache License 2.0, https://www.apache.org/licenses/LICENSE-2.0 |
| Copyright | EMBL - European Bioinformatics Institute (EMBL-EBI) |

On the copyright holder: the repository's `LICENSE` is the unfilled Apache 2.0 text (its last paragraph still reads `Copyright [yyyy] [name of copyright owner]`) and the repository has no `NOTICE` file. The holder is named by the source file headers of the repository (`Copyright 2018 EMBL - European Bioinformatics Institute`) and by the hts-specs file `test/vcf/LICENSE`, which says of these test files: `These are Copyright EBI and the project is Apache 2.0 licensed.` The test files themselves carry no header.

Selection: every `*.vcf` file in the folders `passed/` of the versions 4.1 to 4.5, except `complexfile_passed_000.vcf`, plus the nine files of `evidence/passed/` of the versions 4.3 to 4.5. 170 files:

| Version | Files | Bytes |
|---|---|---|
| v4.1 | 25 | 17750 |
| v4.2 | 26 | 18903 |
| v4.3 | 30 | 21074 |
| v4.4 | 43 | 35210 |
| v4.5 | 46 | 39436 |

The sample names `HG00096` and `HG00097` appear in the column line of many of these files. They are only names; the records are made-up values (the same few genotype values repeat at invented positions).

## hts-specs (samtools)

| | |
|---|---|
| Repository | https://github.com/samtools/hts-specs |
| Path | `examples/vcf/sv44.vcf` (stored here as `hts-specs/v4.4/sv44.vcf`, 2006 bytes) |
| Commit fetched | `510c107ba89aa13113818c9e4fa3071283cb7f7b` (2026-08-12) |
| Licence | Apache License 2.0, as stated for this file in `test/vcf/LICENSE` of the same repository: `examples/vcf/sv44.vcf: Copyright Daniel Cameron, 2022. Apache 2.0 license.` |
| Copyright | Daniel Cameron, 2022 |

## Left out on purpose

| File or folder | Reason |
|---|---|
| `complexfile_passed_000.vcf`, every version | hts-specs `test/vcf/LICENSE` says it looks like a subset of 1000 Genomes data and may be covered by the 1000 Genomes terms instead; not clearly one of the two grants above |
| hts-specs `examples/vcf/simple.vcf` | copied from the VCF specification text; its origin is unknown (the same example is in VCFtools, which is LGPLv3), so its licence is not clear |
| hts-specs `test/vcf/4.5/passed/zero_length_LAA.vcf` | not part of the approved selection (Apache 2.0, Copyright Daniel Cameron 2024 per the hts-specs `test/vcf/LICENSE`; it could be added) |
| the rest of hts-specs `test/vcf/` | it mirrors the vcf-validator files already taken, so it adds nothing and one origin per file is clearer |
| vcf-validator `failed/` folders | meant to fail validation |
| vcf-validator `evidence/failed/` | meant to fail validation |
| vcf-validator `assembly_checker/` | files of 46 to 56 KB derived from 1000 Genomes data, which need a FASTA file next to them; real data, and not self-contained |
| vcf-validator `compressed_files/` | compressed files (gzip, bzip2 and others); the test reads plain text |
| vcf-validator `test/input_files/assembly_report/` and `test/input_files/fasta/` | no VCF files (assembly reports and reference sequences) |
| anything from the VCF specification text | not a file of its own and not clearly licensed for this use |
