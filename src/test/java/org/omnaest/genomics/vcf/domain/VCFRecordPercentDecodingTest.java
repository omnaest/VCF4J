package org.omnaest.genomics.vcf.domain;

import static org.junit.Assert.assertEquals;

import java.util.Collections;
import java.util.Map;

import org.junit.Test;
import org.omnaest.genomics.vcf.domain.VCFRecord.AdditionalInfo;

/**
 * Which reads of a {@link VCFRecord} decode percent encoded values, and for which version.<br>
 * <br>
 * Rules:
 * <ul>
 * <li>A record built with the original constructor, which names no version, decodes nothing.</li>
 * <li>A record built with a {@link VCFVersion} whose values are percent encoded decodes in {@link VCFRecord#parseInfo()}, the reads built on it, and
 * {@link VCFRecord#parseSampleFields()}. A record built with an older version, or with null, decodes nothing.</li>
 * <li>{@link VCFRecord#getInfo()} and {@link VCFRecord#getSampleFields()} return the raw text for every version.</li>
 * </ul>
 */
public class VCFRecordPercentDecodingTest
{
    private static final String INFO = "DP=1;GENEINFO=a%3Ab;NOTE=x%2Cy";

    private static VCFRecord record(VCFVersion version)
    {
        Map<String, String> sampleFields = Collections.singletonMap("NA00001", "0/1:a%3Ab:p%25");
        return new VCFRecord("20", "1", ".", "A", "C", ".", "PASS", INFO, "GT:NT:PC", sampleFields, version);
    }

    private static VCFRecord recordWithoutVersion()
    {
        Map<String, String> sampleFields = Collections.singletonMap("NA00001", "0/1:a%3Ab:p%25");
        return new VCFRecord("20", "1", ".", "A", "C", ".", "PASS", INFO, "GT:NT:PC", sampleFields);
    }

    private static String sampleValue(VCFRecord record, String format)
    {
        return record.parseSampleFields()
                     .get()
                     .get("NA00001")
                     .get(format);
    }

    @Test
    public void testOriginalConstructorDecodesNothing() throws Exception
    {
        VCFRecord record = recordWithoutVersion();
        assertEquals("a%3Ab", record.parseInfo()
                                    .get("GENEINFO"));
        assertEquals("a%3Ab", record.getInfo(AdditionalInfo.GENEINFO));
        assertEquals("a%3Ab", sampleValue(record, "NT"));
        assertEquals("p%25", sampleValue(record, "PC"));
    }

    @Test
    public void testNullVersionDecodesNothing() throws Exception
    {
        VCFRecord record = record(null);
        assertEquals("a%3Ab", record.parseInfo()
                                    .get("GENEINFO"));
        assertEquals("a%3Ab", sampleValue(record, "NT"));
    }

    @Test
    public void testVersionsBefore43DecodeNothing() throws Exception
    {
        for (VCFVersion version : new VCFVersion[] {VCFVersion.V4_1, VCFVersion.V4_2})
        {
            VCFRecord record = record(version);
            assertEquals(version.name(), "a%3Ab", record.parseInfo()
                                                        .get("GENEINFO"));
            assertEquals(version.name(), "a%3Ab", sampleValue(record, "NT"));
            assertEquals(version.name(), "p%25", sampleValue(record, "PC"));
        }
    }

    @Test
    public void testVersionsSince43DecodeInfoAndSamples() throws Exception
    {
        for (VCFVersion version : new VCFVersion[] {VCFVersion.V4_3, VCFVersion.V4_4})
        {
            VCFRecord record = record(version);
            assertEquals(version.name(), "a:b", record.parseInfo()
                                                      .get("GENEINFO"));
            assertEquals(version.name(), "a:b", record.getInfo(AdditionalInfo.GENEINFO));
            assertEquals(version.name(), "a:b", sampleValue(record, "NT"));
            assertEquals(version.name(), "p%", sampleValue(record, "PC"));
            assertEquals(version.name(), "0/1", sampleValue(record, "GT"));
        }
    }

    @Test
    public void testRawReadsNeverDecode() throws Exception
    {
        VCFRecord record = record(VCFVersion.V4_4);
        assertEquals(INFO, record.getInfo());
        assertEquals("0/1:a%3Ab:p%25", record.getSampleFields()
                                             .get("NA00001"));
    }

    @Test
    public void testSampleValueWithoutAnythingToDecodeIsUnchanged() throws Exception
    {
        Map<String, String> sampleFields = Collections.singletonMap("NA00001", "0/1:plain:");
        VCFRecord record = new VCFRecord("20", "1", ".", "A", "C", ".", "PASS", "DP=1", "GT:NT:PC", sampleFields, VCFVersion.V4_3);
        assertEquals("plain", sampleValue(record, "NT"));
    }
}
