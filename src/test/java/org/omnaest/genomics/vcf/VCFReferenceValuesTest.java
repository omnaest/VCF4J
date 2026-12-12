package org.omnaest.genomics.vcf;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;
import java.util.stream.Stream;

import org.junit.Test;
import org.omnaest.genomics.vcf.components.parser.VCFParser;
import org.omnaest.genomics.vcf.domain.VCFData;
import org.omnaest.genomics.vcf.domain.VCFFieldDefinition;
import org.omnaest.genomics.vcf.domain.VCFRecord;
import org.omnaest.genomics.vcf.domain.VCFRecord.AdditionalInfo;
import org.omnaest.genomics.vcf.domain.VCFVersion;

/**
 * Hand picked values of a few of the reference files below <code>src/test/resources/reference</code>, read through {@link VCFUtils#read()}. The expected
 * values are those of the file, as read from the file text, and not those the library gave. {@link VCFReferenceFilesTest} checks every file generally, this
 * class checks single values that it cannot see: the field definitions, the ALT alleles, the percent decoding and the structural variants.<br>
 * <br>
 * Two known defects are pinned here, each in a test of its own that asserts what the library does today. When one is fixed, its test turns red, and is to be
 * changed to the value named in it:
 * <ul>
 * <li>{@link #testSoleDotInfoGivesTheDotKeyKnownDefect()}</li>
 * <li>{@link #testCommentKeyWithUnderscoreIsDroppedKnownDefect()}</li>
 * </ul>
 */
public class VCFReferenceValuesTest
{
    private static final String VALIDATOR_42 = "/reference/vcf-validator/v4.2/";
    private static final String VALIDATOR_43 = "/reference/vcf-validator/v4.3/";
    private static final String SV44         = "/reference/hts-specs/v4.4/sv44.vcf";

    private static VCFData read(String resource) throws IOException
    {
        try (InputStream inputStream = VCFReferenceValuesTest.class.getResourceAsStream(resource))
        {
            assertNotNull("Missing resource " + resource, inputStream);
            return VCFUtils.read()
                           .from(inputStream)
                           .parse();
        }
    }

    private static List<VCFRecord> recordsOf(VCFData vcfData)
    {
        return vcfData.getRecords()
                      .collect(Collectors.toList());
    }

    private static VCFRecord record(List<VCFRecord> records, String chromosome, String position)
    {
        List<VCFRecord> matches = records.stream()
                                         .filter(record -> chromosome.equals(record.getChromosome()) && position.equals(record.getPosition()))
                                         .collect(Collectors.toList());
        assertEquals("records at " + chromosome + ":" + position, 1, matches.size());
        return matches.get(0);
    }

    private static List<String> keys(Map<String, VCFFieldDefinition> fields)
    {
        return new ArrayList<>(fields.keySet());
    }

    @Test
    public void testInfoDefinitionsOfPassedMetaInfo() throws Exception
    {
        VCFData vcfData = read(VALIDATOR_42 + "passed_meta_info.vcf");

        assertEquals(VCFVersion.V4_2, vcfData.getMetaInfo()
                                             .getVersion());
        Map<String, VCFFieldDefinition> infoFields = vcfData.getMetaInfo()
                                                            .getInfoFields();
        assertEquals(Arrays.asList("ID1", "ID2", "ID3", "ID4", "ID5", "ID6"), keys(infoFields));
        assertTrue(vcfData.getMetaInfo()
                          .getFormatFields()
                          .isEmpty());

        VCFFieldDefinition escapedQuotes = infoFields.get("ID2");
        assertEquals("2", escapedQuotes.getNumber());
        assertEquals("Float", escapedQuotes.getType());
        assertEquals("Info field with \"escaped quotes\"", escapedQuotes.getDescription());

        VCFFieldDefinition emptyDescription = infoFields.get("ID3");
        assertEquals("A", emptyDescription.getNumber());
        assertEquals("Flag", emptyDescription.getType());
        assertEquals("", emptyDescription.getDescription());
        assertEquals("", infoFields.get("ID5")
                                   .getDescription());

        assertEquals("Description, with punctuation symbols.", infoFields.get("ID6")
                                                                         .getDescription());
        assertEquals("R", infoFields.get("ID6")
                                    .getNumber());
    }

    @Test
    public void testRecordOfPassedMetaInfoHasNoFormatAndNoSamples() throws Exception
    {
        List<VCFRecord> records = recordsOf(read(VALIDATOR_42 + "passed_meta_info.vcf"));

        assertEquals(1, records.size());
        VCFRecord record = records.get(0);
        assertEquals("1", record.getChromosome());
        assertEquals("123", record.getPosition());
        assertEquals("TC", record.getReference());
        assertEquals("T", record.getAlternativeAlleles());
        assertEquals(".", record.getQuality());
        assertEquals(".", record.getFilter());
        assertEquals(".", record.getInfo());
        assertNull(record.getFormat());
        assertTrue(record.getSampleFields()
                         .isEmpty());
    }

    /**
     * KNOWN DEFECT, found with passed_meta_info.vcf of VCF 4.2: the INFO column is the missing value ".", and {@link VCFRecord#parseInfo()} returns the
     * key "." with a null value instead of an empty map. The fix proposed is to read a sole "." as no INFO at all. It is not made, because it changes what
     * a file of VCF 4.1 returns. When it is made, expect an empty map here.
     */
    @Test
    public void testSoleDotInfoGivesTheDotKeyKnownDefect() throws Exception
    {
        VCFRecord record = recordsOf(read(VALIDATOR_42 + "passed_meta_info.vcf")).get(0);

        Map<String, String> info = record.parseInfo();

        assertEquals(Collections.singletonMap(".", null), info);
    }

    @Test
    public void testHeaderOnlyFileHasNoRecordsAndNoFields() throws Exception
    {
        VCFData vcfData = read("/reference/vcf-validator/v4.1/passed_fileformat_header_000.vcf");

        assertEquals(0, recordsOf(vcfData).size());
        assertEquals(VCFVersion.V4_1, vcfData.getMetaInfo()
                                             .getVersion());
        assertEquals("VCFv4.1", vcfData.getMetaInfo()
                                       .getFileFormat());
        assertTrue(vcfData.getMetaInfo()
                          .getInfoFields()
                          .isEmpty());
        assertTrue(vcfData.getMetaInfo()
                          .getFormatFields()
                          .isEmpty());
    }

    @Test
    public void testAlternativeAllelesOfPassedBodyAlt() throws Exception
    {
        VCFData vcfData = read(VALIDATOR_42 + "passed_body_alt.vcf");

        // the file declares no INFO and no FORMAT field, although its records use keys
        assertTrue(vcfData.getMetaInfo()
                          .getInfoFields()
                          .isEmpty());
        assertTrue(vcfData.getMetaInfo()
                          .getFormatFields()
                          .isEmpty());

        List<VCFRecord> records = recordsOf(vcfData);
        assertEquals(20, records.size());

        // position, ALT column, alleles one by one, symbolic: the whole allele in angle brackets
        Object[][] expected = {{"100", "T", Arrays.asList("T"), false}, //
                {"200", "T,G", Arrays.asList("T", "G"), false}, //
                {"300", "T,CT", Arrays.asList("T", "CT"), false}, //
                {"400", "TGA", Arrays.asList("TGA"), false}, //
                {"500", ".A", Arrays.asList(".A"), false}, //
                {"600", "A.", Arrays.asList("A."), false}, //
                {"700", "<DEL>", Arrays.asList("<DEL>"), true}, //
                {"800", "<INS>", Arrays.asList("<INS>"), true}, //
                {"900", "<DUP>", Arrays.asList("<DUP>"), true}, //
                {"1000", "<INV>", Arrays.asList("<INV>"), true}, //
                {"1100", "<CNV>", Arrays.asList("<CNV>"), true}, //
                {"1200", "<DUP:TANDEM>", Arrays.asList("<DUP:TANDEM>"), true}, //
                {"1300", "<DEL:ME:SOME1>", Arrays.asList("<DEL:ME:SOME1>"), true}, //
                {"1400", "<INS:ME:SOME2>", Arrays.asList("<INS:ME:SOME2>"), true}, //
                {"1500", "*", Arrays.asList("*"), false}, //
                {"1600", "]1:100]AGT", Arrays.asList("]1:100]AGT"), false}, //
                {"1700", "[1:100[AGT", Arrays.asList("[1:100[AGT"), false}, //
                {"1800", "AGT]1:100]", Arrays.asList("AGT]1:100]"), false}, //
                {"1900", "AGT[1:100[", Arrays.asList("AGT[1:100["), false}, //
                {"1900", ".", Collections.emptyList(), false}};
        for (int ii = 0; ii < expected.length; ii++)
        {
            VCFRecord record = records.get(ii);
            String message = "record " + ii + " at " + expected[ii][0];
            assertEquals(message, expected[ii][0], record.getPosition());
            assertEquals(message, expected[ii][1], record.getAlternativeAlleles());
            assertEquals(message, expected[ii][2], record.getAlternativeAlleleList());
            assertEquals(message, expected[ii][3], record.hasSymbolicAlternativeAllele());
        }

        // the keys of the records are read although nothing declares them
        assertEquals("2184", records.get(0)
                                    .parseInfo()
                                    .get("AN"));
        assertEquals("249,295", records.get(1)
                                       .parseInfo()
                                       .get("AC"));
    }

    @Test
    public void testInfoValuesOfPassedBodyInfoOfVersion43() throws Exception
    {
        VCFData vcfData = read(VALIDATOR_43 + "passed_body_info.vcf");

        assertEquals(VCFVersion.V4_3, vcfData.getMetaInfo()
                                             .getVersion());
        List<VCFRecord> records = recordsOf(vcfData);
        assertEquals(51, records.size());

        // the chromosome 0 is a chromosome like any other
        assertEquals(4, records.stream()
                               .filter(record -> "0".equals(record.getChromosome()))
                               .count());
        assertEquals("ACGT", record(records, "0", "100").parseInfo()
                                                        .get("AA"));
        assertEquals(".", record(records, "0", "200").parseInfo()
                                                     .get("AA"));
        assertEquals("-", record(records, "0", "300").parseInfo()
                                                     .get("AA"));
        assertEquals("1.1e-123", record(records, "2", "200").parseInfo()
                                                            .get("AF"));
        assertEquals("1.1e-123", record(records, "2", "200").getInfo(AdditionalInfo.AF));
    }

    /**
     * The decoding is restricted to the eight codes of the specification: %3A, %3B, %3D, %25, %2C, %0D, %0A and %09. The value "%03A" is no code of them,
     * the 0 and the 3 stand before the A, so it stays as it is, as do "%03B".
     */
    @Test
    public void testOnlyTheCodesOfTheSpecificationAreDecoded() throws Exception
    {
        List<VCFRecord> records = recordsOf(read(VALIDATOR_43 + "passed_body_info.vcf"));
        VCFRecord record = record(records, "19", "100");

        assertEquals("MY3=0.777%03A-0.123%03B0.5%3D-0.987%0A;RSQ=0.4319", record.getInfo());
        Map<String, String> info = record.parseInfo();

        assertEquals("0.777%03A-0.123%03B0.5=-0.987\n", info.get("MY3"));
        assertEquals("0.4319", info.get("RSQ"));
        assertFalse("RSQ is not declared in the file", read(VALIDATOR_43 + "passed_body_info.vcf").getMetaInfo()
                                                                                                  .getInfoFields()
                                                                                                  .containsKey("RSQ"));
    }

    @Test
    public void testMetaLinesWithListsDoNotDefineFields() throws Exception
    {
        VCFData vcfData = read(VALIDATOR_43 + "passed_meta_meta.vcf");

        assertEquals(VCFVersion.V4_3, vcfData.getMetaInfo()
                                             .getVersion());
        assertEquals(1, recordsOf(vcfData).size());
        assertTrue(vcfData.getMetaInfo()
                          .getInfoFields()
                          .isEmpty());
        assertTrue(vcfData.getMetaInfo()
                          .getFormatFields()
                          .isEmpty());
    }

    @Test
    public void testStructuralVariantFileHasItsFields() throws Exception
    {
        VCFData vcfData = read(SV44);

        assertEquals(VCFVersion.V4_4, vcfData.getMetaInfo()
                                             .getVersion());
        assertEquals(Arrays.asList("MATEID", "END", "CIPOS", "SVLEN", "CILEN", "EVENT", "EVENTTYPE", "SVCLAIM", "IMPRECISE"), keys(vcfData.getMetaInfo()
                                                                                                                                          .getInfoFields()));
        assertEquals(Arrays.asList("GT"), keys(vcfData.getMetaInfo()
                                                      .getFormatFields()));
        assertEquals(9, recordsOf(vcfData).size());
    }

    @Test
    public void testStructuralVariantRecords() throws Exception
    {
        List<VCFRecord> records = recordsOf(read(SV44));

        VCFRecord symbolicDeletion = records.get(1);
        assertEquals("<DEL>", symbolicDeletion.getAlternativeAlleles());
        assertEquals("2", symbolicDeletion.getInfo(AdditionalInfo.SVLEN));
        assertEquals("DJ", symbolicDeletion.getInfoValue(AdditionalInfo.SVCLAIM)
                                           .get());
        assertEquals("4", symbolicDeletion.getInfo(AdditionalInfo.END));
        assertTrue(symbolicDeletion.hasSymbolicAlternativeAllele());

        VCFRecord splitDeletion = records.get(4);
        assertEquals("<DEL>", splitDeletion.getAlternativeAlleles());
        assertEquals("D", splitDeletion.getInfoValue(AdditionalInfo.SVCLAIM)
                                       .get());

        VCFRecord duplication = records.get(6);
        assertEquals("<DUP>", duplication.getAlternativeAlleles());
        assertEquals("3", duplication.getInfo(AdditionalInfo.SVLEN));
        assertEquals("0,5", duplication.parseInfo()
                                       .get("CIPOS"));
        assertTrue(duplication.hasSymbolicAlternativeAllele());

        VCFRecord insertion = records.get(7);
        assertEquals("<INS>", insertion.getAlternativeAlleles());
        assertTrue(insertion.parseInfo()
                            .containsKey("IMPRECISE"));
        assertNull(insertion.parseInfo()
                            .get("IMPRECISE"));
        assertEquals("-50,50", insertion.parseInfo()
                                        .get("CILEN"));
        assertEquals("100", insertion.getInfo(AdditionalInfo.SVLEN));
        assertTrue(insertion.hasSymbolicAlternativeAllele());
    }

    @Test
    public void testBreakendsAreNoSymbolicAlleles() throws Exception
    {
        List<VCFRecord> records = recordsOf(read(SV44));

        assertEquals("T[chrA:5[", records.get(2)
                                         .getAlternativeAlleles());
        assertEquals("delbp1", records.get(2)
                                      .getId());
        assertEquals("]chrA:2]A", records.get(3)
                                         .getAlternativeAlleles());
        assertEquals(".CCCCCCG", records.get(8)
                                        .getAlternativeAlleles());
        for (int index : new int[] {2, 3, 8})
        {
            VCFRecord record = records.get(index);
            assertEquals(Arrays.asList(record.getAlternativeAlleles()), record.getAlternativeAlleleList());
            assertFalse("record " + index, record.hasSymbolicAlternativeAllele());
        }
    }

    @Test
    public void testLineEndsOfTheCarriageReturnFileDoNotReachTheValues() throws Exception
    {
        List<VCFRecord> records = recordsOf(read(SV44));

        for (VCFRecord record : records)
        {
            assertEquals("0/1".length(), record.getSampleFields()
                                               .values()
                                               .iterator()
                                               .next()
                                               .length());
            assertFalse(record.getInfo()
                              .contains("\r"));
        }
    }

    /**
     * KNOWN DEFECT, found with sv44.vcf: the line <code>##custom_header_field_containing_chr_seq=ATGCGAAAAAAATGT</code> is read without an error and does
     * not stop the file, but the key of the header line is not kept in the comments of the parser, because the key pattern of the parser takes letters and
     * digits only and the key has underscores. The parser keeps <code>##contig</code>. Widening the pattern changes the comments of files of VCF 4.1, so it
     * is not made. When it is, expect the value to be there.
     */
    @Test
    public void testCommentKeyWithUnderscoreIsDroppedKnownDefect() throws Exception
    {
        Path file = Paths.get(VCFReferenceValuesTest.class.getResource(SV44)
                                                          .toURI());
        try (Stream<String> lines = Files.lines(file, StandardCharsets.UTF_8))
        {
            VCFParser parser = VCFUtils.getParserManager()
                                       .getInstance(lines.filter(line -> !line.trim()
                                                                              .isEmpty()));
            long records = parser.getRecords()
                                 .count();
            Map<String, List<String>> comments = parser.getComments();

            assertEquals(9, records);
            assertEquals(Arrays.asList("<ID=chrA,length=1000000>"), comments.get("contig"));
            assertFalse(comments.containsKey("custom_header_field_containing_chr_seq"));
        }
    }
}
