package org.omnaest.genomics.vcf;

import static org.junit.Assert.assertEquals;

import java.util.Arrays;
import java.util.List;
import java.util.stream.Collectors;

import org.junit.Test;
import org.omnaest.genomics.vcf.components.VCFParserManager.NoParserAvailableException;
import org.omnaest.genomics.vcf.domain.VCFData;
import org.omnaest.genomics.vcf.domain.VCFRecord;
import org.omnaest.genomics.vcf.domain.VCFVersion;

/**
 * The version fallback and the percent decoding of the sample values, as the reader {@link VCFUtils#read()} shows them.<br>
 * <br>
 * Rules:
 * <ul>
 * <li>A file of an older VCF 4.x (VCFv4.0) is read with the rules of VCF 4.1: {@link VCFData.VCFMetaInfo#getVersion()} is V4_1 and
 * {@link VCFData.VCFMetaInfo#getFileFormat()} keeps the declared text.</li>
 * <li>A file of a newer VCF 4.x (VCFv4.5, VCFv4.10) is read with the rules of VCF 4.4: getVersion() is V4_4, getFileFormat() keeps the declared text, and the
 * values are percent decoded.</li>
 * <li>A file of another major version (VCFv5.0, VCFv3.3) is refused with a {@link NoParserAvailableException}.</li>
 * <li>{@link VCFRecord#parseSampleFields()} returns percent decoded values for a file of VCF 4.3 or later and the raw values for an older one.
 * {@link VCFRecord#getSampleFields()} and {@link VCFRecord#getInfo()} stay raw for every file. The sample column is split at the colons first, so that an
 * encoded colon never splits a value.</li>
 * </ul>
 */
public class VCFVersionFallbackTest
{
    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA00001\n";

    private static String file(String fileFormat, String info, String format, String sample)
    {
        return "##fileformat=" + fileFormat + "\n" + COLUMNS + "20\t1\t.\tA\tC\t.\tPASS\t" + info + "\t" + format + "\t" + sample + "\n";
    }

    private static VCFData parse(String content)
    {
        return VCFUtils.read()
                       .from(content)
                       .parse();
    }

    private static VCFRecord firstRecord(String content)
    {
        return parse(content).getRecords()
                             .collect(Collectors.toList())
                             .get(0);
    }

    @Test
    public void testOlderVersionIsReadWithTheRulesOf41() throws Exception
    {
        VCFData vcfData = parse(file("VCFv4.0", "DP=1;NOTE=50%25", "GT:NT", "0/1:a%3Ab"));

        assertEquals(VCFVersion.V4_1, vcfData.getMetaInfo()
                                             .getVersion());
        assertEquals("VCFv4.0", vcfData.getMetaInfo()
                                       .getFileFormat());
        assertEquals(1, vcfData.getRecords()
                               .count());

        VCFRecord record = vcfData.getRecords()
                                  .findFirst()
                                  .get();
        assertEquals("50%25", record.parseInfo()
                                    .get("NOTE"));
        assertEquals("a%3Ab", record.parseSampleFields()
                                    .get()
                                    .get("NA00001")
                                    .get("NT"));
    }

    @Test
    public void testNewerVersionIsReadWithTheRulesOf44() throws Exception
    {
        VCFData vcfData = parse(file("VCFv4.5", "DP=1;NOTE=a%3Bb%3Dc%2C50%25", "GT:NT", "0/1:a%3Ab"));

        assertEquals(VCFVersion.V4_4, vcfData.getMetaInfo()
                                             .getVersion());
        assertEquals("VCFv4.5", vcfData.getMetaInfo()
                                       .getFileFormat());

        VCFRecord record = vcfData.getRecords()
                                  .findFirst()
                                  .get();
        assertEquals("a;b=c,50%", record.parseInfo()
                                        .get("NOTE"));
        assertEquals("a:b", record.parseSampleFields()
                                  .get()
                                  .get("NA00001")
                                  .get("NT"));
    }

    @Test
    public void testTwoDigitMinorIsNewerNotTheFirstVersion() throws Exception
    {
        VCFData vcfData = parse(file("VCFv4.10", "NOTE=50%25", "GT:NT", "0/1:a%3Ab"));

        assertEquals(VCFVersion.V4_4, vcfData.getMetaInfo()
                                             .getVersion());
        assertEquals("VCFv4.10", vcfData.getMetaInfo()
                                        .getFileFormat());
        assertEquals("50%", vcfData.getRecords()
                                   .findFirst()
                                   .get()
                                   .parseInfo()
                                   .get("NOTE"));
    }

    @Test(expected = NoParserAvailableException.class)
    public void testAnotherMajorVersionIsRefused() throws Exception
    {
        parse(file("VCFv5.0", "DP=1", "GT", "0/1"));
    }

    @Test(expected = NoParserAvailableException.class)
    public void testAnOlderMajorVersionIsRefused() throws Exception
    {
        parse(file("VCFv3.3", "DP=1", "GT", "0/1"));
    }

    @Test
    public void testFileFormatWithSurroundingWhitespaceAndOtherCaseIsRead() throws Exception
    {
        VCFData vcfData = parse(file("vcfv4.2 ", "DP=1", "GT", "0/1"));
        assertEquals(VCFVersion.V4_2, vcfData.getMetaInfo()
                                             .getVersion());
        assertEquals("vcfv4.2 ", vcfData.getMetaInfo()
                                        .getFileFormat());
    }

    @Test
    public void testSampleValueIsDecodedSince43() throws Exception
    {
        VCFRecord record = firstRecord(file("VCFv4.3", "DP=1", "GT:NT", "0/1:a%3Ab"));
        assertEquals("a:b", record.parseSampleFields()
                                  .get()
                                  .get("NA00001")
                                  .get("NT"));
        assertEquals("0/1", record.parseSampleFields()
                                  .get()
                                  .get("NA00001")
                                  .get("GT"));
    }

    @Test
    public void testSampleValueStaysRawBefore43() throws Exception
    {
        VCFRecord record = firstRecord(file("VCFv4.2", "DP=1", "GT:NT", "0/1:a%3Ab"));
        assertEquals("a%3Ab", record.parseSampleFields()
                                    .get()
                                    .get("NA00001")
                                    .get("NT"));
    }

    @Test
    public void testSampleValueIsDecodedInVersion44() throws Exception
    {
        VCFRecord record = firstRecord(file("VCFv4.4", "DP=1", "GT:NT", "0/1:a%3Ab"));
        assertEquals("a:b", record.parseSampleFields()
                                  .get()
                                  .get("NA00001")
                                  .get("NT"));
    }

    @Test
    public void testRawReadsStayRawSince43() throws Exception
    {
        VCFRecord record = firstRecord(file("VCFv4.3", "NOTE=a%3Bb", "GT:NT", "0/1:a%3Ab"));
        assertEquals("NOTE=a%3Bb", record.getInfo());
        assertEquals("0/1:a%3Ab", record.getSampleFields()
                                        .get("NA00001"));
    }

    @Test
    public void testSampleColumnIsSplitBeforeItIsDecoded() throws Exception
    {
        VCFRecord record = firstRecord(file("VCFv4.3", "DP=1", "GT:NT:DP", "0/1:a%3Ab%3Ac:7"));
        assertEquals(Arrays.asList("GT", "NT", "DP"), record.parseSampleFields()
                                                            .get()
                                                            .get("NA00001")
                                                            .keySet()
                                                            .stream()
                                                            .collect(Collectors.toList()));
        assertEquals("a:b:c", record.parseSampleFields()
                                    .get()
                                    .get("NA00001")
                                    .get("NT"));
        assertEquals("7", record.parseSampleFields()
                                .get()
                                .get("NA00001")
                                .get("DP"));
    }

    @Test
    public void testSampleDecodingIsSinglePassAndKnowsTheEightCodesOnly() throws Exception
    {
        VCFRecord record = firstRecord(file("VCFv4.3", "DP=1", "GT:NT", "0/1:%253A"));
        assertEquals("%3A", record.parseSampleFields()
                                  .get()
                                  .get("NA00001")
                                  .get("NT"));

        List<String> codes = Arrays.asList("%3A", "%3B", "%3D", "%25", "%2C", "%0D", "%0A", "%09");
        List<String> decoded = Arrays.asList(":", ";", "=", "%", ",", "\r", "\n", "\t");
        for (int ii = 0; ii < codes.size(); ii++)
        {
            VCFRecord codeRecord = firstRecord(file("VCFv4.3", "DP=1", "GT:NT", "0/1:x" + codes.get(ii) + "y"));
            assertEquals(codes.get(ii), "x" + decoded.get(ii) + "y", codeRecord.parseSampleFields()
                                                                               .get()
                                                                               .get("NA00001")
                                                                               .get("NT"));
        }

        VCFRecord unknownCode = firstRecord(file("VCFv4.3", "DP=1", "GT:NT", "0/1:%41%7C%3"));
        assertEquals("%41%7C%3", unknownCode.parseSampleFields()
                                            .get()
                                            .get("NA00001")
                                            .get("NT"));
    }
}
