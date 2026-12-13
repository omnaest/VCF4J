# VCF4J

Java utility for parsing the variant call format file content

See [Variant Call Format Wikipedia](https://en.wikipedia.org/wiki/Variant_Call_Format)

# Supported versions

VCF 4.1, 4.2, 4.3 and 4.4 are supported.

- Older 4.x files (like VCFv4.0) are read with the 4.1 rules, and newer 4.x files (like VCFv4.5 or VCFv4.10) with the 4.4 rules. `VCFMetaInfo.getFileFormat()` keeps the declared text, `getVersion()` returns the version whose rules were applied.
- Files of another major version (like VCFv5.0 or VCFv3.3) are refused.
- Values are percent decoded for 4.3 and later: `VCFRecord.parseInfo()` and the reads built on it, and `VCFRecord.parseSampleFields()`. The raw reads `getInfo()` and `getSampleFields()` return the text of the file.

# Missing INFO, header keys and chromosome names

- An INFO column that is exactly `.` is the missing value, for every version: `VCFRecord.parseInfo()` and every read built on it (`getInfo(AdditionalInfo)`, `getInfoValue`, `getInfoExists`, `hasInfo`, `getInfoTokens`, `getInfoTokenGroups` and the rest) have no keys then. The raw `getInfo()` still returns `.`. The column is not trimmed, and a `.` next to other keys (`DB;.`) is read as written.
- The `##key=value` header lines are kept in `VCFParser.getComments()` for a key of letters, digits, `_`, `.` and `-` (like `##bcftools_viewVersion=1.9`). The value is everything after the first `=`. The specifications of VCF 4.1 to 4.5 name no character set for the key of such a line, so this is the set the library chooses; a line with another key (an empty one, or one with a space) is not kept.
- A chromosome name is looked up the way the records are grouped by chromosome: in upper case, with every `CHR` removed. So `1`, `chr1`, `CHR1` and `Chr1` are the same chromosome in `getPositionToReplacementForChromosome`, `applyToChromosomeSequence` and `applyToChromosomeCodeAndPositionSequence`, and `ChromosomeAndPositionReplacement.getChromosome()` returns that key (`1`). Other differences in the name stay: `chrM` is `M` and not `MT`, `chrUn_gl000220` is `UN_GL000220`, and a `CHR` inside a name is removed too (`HSCHR6_MHC_COX` is `HS6_MHC_COX`). The function is `GenomeApplicatorImpl.normalizeChromosome(String)`.

# Writing

`VCFUtils.write(records)` followed by `into(...)` writes the records as a VCF file of the version the records declare (`VCFRecord.getVersion()`: the version a record was read with, or built with).

- The `##fileformat` line names the version of the first record. For records without a version (built with the constructor that takes none) and for an empty stream it is `VCFv4.2`. A record without a version follows the header and is written as it is.
- Records that declare different versions in one write are refused with an `IllegalArgumentException` that names both versions. A stream that starts with records without a version and declares a version other than 4.2 later is refused as well. `into(Writer)` then holds what was written before the refusal, and is closed.
- A file of VCFv4.0 or VCFv4.5 is read with the rules of 4.1 or 4.4 (see above), so it is written as `VCFv4.1` or `VCFv4.4`.
- `into(File, Charset)` fails with a `CharacterCodingException` if the charset cannot encode a character, and never leaves a partial file: it writes into a temporary file (`vcf4j-<id>.tmp`) next to the target and moves it onto the target when it is complete. A failure removes the temporary file and keeps an existing target as it was. A target that another process holds open makes the write fail, and the attributes of an existing target are not kept.
- `into(Writer)` closes the writer, after a successful write and after a failed one.

# Reference files

The tests read public reference VCF files of others (the passed files of the EMBL-EBI vcf-validator for VCF 4.1 to 4.5, and the structural variant example of hts-specs) from `src/test/resources/reference`. They are under the Apache License 2.0, unmodified except for the `##fileformat` line of eight files and the line endings of one; their origin, copyright, those changes and the files left out are in `src/test/resources/reference/NOTICE.md`.

# Example
## Parsing

     VCFData vcfData = VCFUtils.read()
                               .from(new File("genome.vcf"))
                               .parse();

## Parsing and writing

    VCFUtils.write(VCFUtils.read()
                           .fromFile("input.vcf")
                           .parseOnce()
                           .filter(record -> record.getInfoValue(AdditionalInfo.CLIN_risk_factor)
                                                   .isPresent()))
            .intoFile("output.vcf");
            
# Maven Snapshots

    <dependency>
      <groupId>org.omnaest.genomics</groupId>
      <artifactId>VCF4J</artifactId>
      <version>0.0.1-SNAPSHOT</version>
    </dependency>
    
    <repositories>
        <repository>
            <id>ossrh</id>
            <url>https://oss.sonatype.org/content/repositories/snapshots</url>
            <snapshots>
                <enabled>true</enabled>
            </snapshots>
        </repository>
    </repositories>