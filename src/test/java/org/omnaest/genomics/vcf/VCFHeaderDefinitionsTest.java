package org.omnaest.genomics.vcf;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;

import org.junit.Test;
import org.omnaest.genomics.vcf.components.parser.VCFParser;
import org.omnaest.genomics.vcf.domain.VCFData;
import org.omnaest.genomics.vcf.domain.VCFFieldDefinition;
import org.omnaest.genomics.vcf.domain.VCFRecord;

/**
 * The ##INFO and ##FORMAT definitions as the {@link VCFData.VCFMetaInfo} of a read file returns them, and the fixtures of the version tests.<br>
 * <br>
 * Rules:
 * <ul>
 * <li>{@link VCFData.VCFMetaInfo#getInfoFields()} and {@link VCFData.VCFMetaInfo#getFormatFields()} are parsed once per {@link VCFData}: repeated calls, also
 * through repeated {@link VCFData#getMetaInfo()} calls, return the same map.</li>
 * <li>The maps are unmodifiable, in the order of the file, and never null: they are empty if the file has no such lines.</li>
 * <li>If an ID is defined more than once, the later definition wins.</li>
 * <li>Inside a quoted description an escaped quote becomes a quote and an escaped backslash a backslash, for a file of every version.</li>
 * <li>Every FILTER value a record of the fixtures version42.vcf and version43.vcf uses, apart from PASS, is declared by a ##FILTER line.</li>
 * </ul>
 */
public class VCFHeaderDefinitionsTest
{
    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA00001\n";

    private static VCFData parse(String fileFormat, String... headerLines)
    {
        return VCFUtils.read()
                       .from("##fileformat=" + fileFormat + "\n" + String.join("\n", headerLines) + "\n" + COLUMNS + "20\t1\t.\tA\tC\t.\tPASS\tDP=1\tGT\t0/1\n")
                       .parse();
    }

    @Test
    public void testDefinitionsAreParsedOnce() throws Exception
    {
        VCFData vcfData = parse("VCFv4.2", "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">", "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">");

        Map<String, VCFFieldDefinition> infoFields = vcfData.getMetaInfo()
                                                            .getInfoFields();
        Map<String, VCFFieldDefinition> formatFields = vcfData.getMetaInfo()
                                                              .getFormatFields();
        assertSame(infoFields, vcfData.getMetaInfo()
                                      .getInfoFields());
        assertSame(formatFields, vcfData.getMetaInfo()
                                        .getFormatFields());

        VCFData.VCFMetaInfo metaInfo = vcfData.getMetaInfo();
        assertSame(metaInfo.getInfoFields(), metaInfo.getInfoFields());
        assertSame(metaInfo.getFormatFields(), metaInfo.getFormatFields());
        assertSame(infoFields.get("DP"), metaInfo.getInfoFields()
                                                 .get("DP"));
    }

    @Test(expected = UnsupportedOperationException.class)
    public void testInfoFieldsAreUnmodifiable() throws Exception
    {
        parse("VCFv4.2", "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">").getMetaInfo()
                                                                                      .getInfoFields()
                                                                                      .clear();
    }

    @Test(expected = UnsupportedOperationException.class)
    public void testFormatFieldsAreUnmodifiable() throws Exception
    {
        parse("VCFv4.2", "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">").getMetaInfo()
                                                                                          .getFormatFields()
                                                                                          .remove("GT");
    }

    @Test(expected = UnsupportedOperationException.class)
    public void testEmptyInfoFieldsAreUnmodifiable() throws Exception
    {
        parse("VCFv4.2").getMetaInfo()
                        .getInfoFields()
                        .put("DP", null);
    }

    @Test
    public void testFieldsAreEmptyAndNotNullWithoutDefinitions() throws Exception
    {
        VCFData vcfData = parse("VCFv4.4");
        assertNotNull(vcfData.getMetaInfo()
                             .getInfoFields());
        assertNotNull(vcfData.getMetaInfo()
                             .getFormatFields());
        assertTrue(vcfData.getMetaInfo()
                          .getInfoFields()
                          .isEmpty());
        assertTrue(vcfData.getMetaInfo()
                          .getFormatFields()
                          .isEmpty());
    }

    @Test
    public void testFieldsOfAFileWithoutAnyHeaderLine() throws Exception
    {
        VCFData vcfData = VCFUtils.read()
                                  .from("##fileformat=VCFv4.1\n" + COLUMNS + "20\t1\t.\tA\tC\t.\tPASS\tDP=1\tGT\t0/1\n")
                                  .parse();
        assertTrue(vcfData.getMetaInfo()
                          .getInfoFields()
                          .isEmpty());
    }

    @Test
    public void testOrderOfTheFile() throws Exception
    {
        VCFData vcfData = parse("VCFv4.3", "##INFO=<ID=B,Number=1,Type=String,Description=\"b\">", "##INFO=<ID=A,Number=1,Type=String,Description=\"a\">",
                                "##INFO=<ID=C,Number=1,Type=String,Description=\"c\">");
        assertEquals(Arrays.asList("B", "A", "C"), new ArrayList<>(vcfData.getMetaInfo()
                                                                          .getInfoFields()
                                                                          .keySet()));
    }

    @Test
    public void testLaterDefinitionOfTheSameIdWins() throws Exception
    {
        VCFData vcfData = parse("VCFv4.2", "##INFO=<ID=Q5,Number=1,Type=String,Description=\"first\">", "##INFO=<ID=Q9,Number=1,Type=String,Description=\"between\">",
                                "##INFO=<ID=Q5,Number=2,Type=Integer,Description=\"second\">");
        Map<String, VCFFieldDefinition> infoFields = vcfData.getMetaInfo()
                                                            .getInfoFields();
        assertEquals(Arrays.asList("Q5", "Q9"), new ArrayList<>(infoFields.keySet()));
        assertEquals("second", infoFields.get("Q5")
                                         .getDescription());
    }

    @Test
    public void testEscapedQuoteInAQuotedDescription() throws Exception
    {
        for (String fileFormat : Arrays.asList("VCFv4.1", "VCFv4.2", "VCFv4.3", "VCFv4.4"))
        {
            VCFData vcfData = parse(fileFormat, "##INFO=<ID=Q1,Number=1,Type=String,Description=\"A \\\"quoted\\\" word, with comma\">");
            assertEquals(fileFormat, "A \"quoted\" word, with comma", vcfData.getMetaInfo()
                                                                             .getInfoFields()
                                                                             .get("Q1")
                                                                             .getDescription());
        }
    }

    @Test
    public void testEscapedBackslashInAQuotedDescription() throws Exception
    {
        for (String fileFormat : Arrays.asList("VCFv4.1", "VCFv4.2", "VCFv4.3", "VCFv4.4"))
        {
            VCFData vcfData = parse(fileFormat, "##FORMAT=<ID=Q6,Number=1,Type=String,Description=\"back\\\\slash\">");
            assertEquals(fileFormat, "back\\slash", vcfData.getMetaInfo()
                                                           .getFormatFields()
                                                           .get("Q6")
                                                           .getDescription());
        }
    }

    @Test
    public void testOtherBackslashesStayInAQuotedDescription() throws Exception
    {
        VCFData vcfData = parse("VCFv4.4", "##INFO=<ID=Q7,Number=1,Type=String,Description=\"a\\nb\">");
        assertEquals("a\\nb", vcfData.getMetaInfo()
                                     .getInfoFields()
                                     .get("Q7")
                                     .getDescription());
    }

    @Test
    public void testFixturesDeclareTheFiltersTheirRecordsUse() throws Exception
    {
        for (String resource : Arrays.asList("/version42.vcf", "/version43.vcf"))
        {
            List<String> lines = new java.io.BufferedReader(new java.io.InputStreamReader(this.getClass()
                                                                                              .getResourceAsStream(resource))).lines()
                                                                                                                              .collect(Collectors.toList());
            VCFParser parser = VCFUtils.getParserManager()
                                       .getInstance(lines.stream());
            List<VCFRecord> records = parser.getRecords()
                                            .collect(Collectors.toList());

            List<String> declaredFilters = parser.getComments()
                                                 .getOrDefault("FILTER", new ArrayList<>())
                                                 .stream()
                                                 .map(definition -> definition.replaceAll("^<ID=([^,>]+).*$", "$1"))
                                                 .collect(Collectors.toList());
            List<String> usedFilters = records.stream()
                                              .map(VCFRecord::getFilter)
                                              .filter(filter -> !"PASS".equals(filter) && !".".equals(filter))
                                              .distinct()
                                              .collect(Collectors.toList());

            assertTrue(resource, usedFilters.contains("q10"));
            assertTrue(resource + " declares " + declaredFilters + " but uses " + usedFilters, declaredFilters.containsAll(usedFilters));
        }
    }
}
