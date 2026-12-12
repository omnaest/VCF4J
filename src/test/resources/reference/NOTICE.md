# Reference VCF files: origin and licence

The VCF files below this folder are test fixtures written by others. They are used by `VCFReferenceFilesTest` and `VCFReferenceValuesTest`, which read each of them through the public API of VCF4J. They are **not part of VCF4J's own source** and are not covered by the licence header of the Java files; each file stays under the licence of its origin, given here.

**All files are unmodified, except the eight files listed under "Changes made to the files" below.** Every other file is a byte-for-byte copy of the file at the commit named below: 162 of the 170 vcf-validator files are identical to the git blob of that commit by SHA-256, and so is the hts-specs file apart from its line endings, which are described under "Changes made to the files". A `.gitattributes` in this folder (`*.vcf -text`) keeps git from converting line endings on add or checkout. Do not reformat, rename or edit the files; to change a case, add a file.

The layout is `<origin>/<version>/<file>`. The `<version>` is the folder the file has at its origin (`v4.1` to `v4.5`). Every file declares that version in its `##fileformat` line, and `VCFReferenceFilesTest` checks it. At their origin this held for all files but two: `passed_ploidy_000.vcf` and `passed_ploidy_001.vcf` said `##fileformat=VCFv4.1` in the folders `v4.2`, `v4.3`, `v4.4` and `v4.5` too. Here those eight files say the version of their folder, see the next section.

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

## Changes made to the files

The Apache License 2.0, section 4(b), requires that a modified file carries notice of the change. The files below were changed in VCF4J on 2026-12-12.

**The eight changed files.** In each, exactly one byte of the first line was replaced, the `1` at the end of `##fileformat=VCFv4.1`. All other bytes, the line endings included, are those of the upstream file; the sizes are unchanged (173 bytes for `passed_ploidy_000.vcf`, 323 for `passed_ploidy_001.vcf`).

| File (below `vcf-validator/`) | Old first line | New first line |
|---|---|---|
| `v4.2/passed_ploidy_000.vcf` and `v4.2/passed_ploidy_001.vcf` | `##fileformat=VCFv4.1` | `##fileformat=VCFv4.2` |
| `v4.3/passed_ploidy_000.vcf` and `v4.3/passed_ploidy_001.vcf` | `##fileformat=VCFv4.1` | `##fileformat=VCFv4.3` |
| `v4.4/passed_ploidy_000.vcf` and `v4.4/passed_ploidy_001.vcf` | `##fileformat=VCFv4.1` | `##fileformat=VCFv4.4` |
| `v4.5/passed_ploidy_000.vcf` and `v4.5/passed_ploidy_001.vcf` | `##fileformat=VCFv4.1` | `##fileformat=VCFv4.5` |

SHA-256 of the upstream files at the commit named above, for those who want to compare: `passed_ploidy_000.vcf` is the same blob in all four folders, `867c7c70eff2b054d9eca621a90c728c5c9100d1d2fe596513de48b81527d2c7`; `passed_ploidy_001.vcf` is `f7206e954a137527dcaf84d25ed727bcf79cd9f44fa85d64504533c21d82ccfa` in `v4.2` and `3e1f34e7eff528074cca41e888537f3e723d47b7106e7bbb01952b899eb18d54` in `v4.3`, `v4.4` and `v4.5`. A changed file equals its upstream file with that one byte put back.

**Why.** The eight files are a copy leftover at their origin, not a deliberate use of the older declaration. The history of the vcf-validator repository shows: commit `34da70e` (2018-02-20, message "update test vcf files for ploidy checks (only v4.1)") put ploidy files into `v4.1/passed/` and removed the `ploidy/` folders of v4.1, v4.2 and v4.3, whose files in v4.2 and v4.3 had declared `VCFv4.2` and `VCFv4.3`; commit `4f75798` (2018-02-21, "restored some test files and updated 4.2 and 4.3 test files") put copies of the v4.1 files back into `v4.2/passed/` and `v4.3/passed/`, with the v4.1 header; the folders v4.4 (commit `313458b`, 2024) and v4.5 (commit `1cd3dce`, 2026) were made from them again. In the same folders every other file, including the `failed_body_samples_ploidy_*` files beside them, declares the version of its folder. The tests of the repository take the validation rules from the version a file declares (`detect_version` in `src/vcf/validator.cpp`; the test helper calls the validator without a version) and not from the folder, so upstream these eight files are checked under the VCF 4.1 rules; no test, no code and no commit message there relies on the older declaration. With the change, each file is read by the parser of the folder it lies in. The change was made on reading the files; the vcf-validator was not run on them.

**The hts-specs file and its line endings.** `hts-specs/v4.4/sv44.vcf` is 2006 bytes with CRLF line ends. The git blob of that commit has LF line ends and 1977 bytes. The copy was taken from a Windows checkout of the repository with `core.autocrlf=true`, which converted the line endings. With every CRLF replaced by LF, its SHA-256 is that of the blob (`372e7f2730725c5253747e258584dadf9e95f3127ba2269eb5b0399c5e719230`); in all else it is the upstream file. It was not changed again by the edit above.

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
