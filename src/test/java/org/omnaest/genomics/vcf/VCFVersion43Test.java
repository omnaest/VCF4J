package org.omnaest.genomics.vcf;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.util.Arrays;
import java.util.List;
import java.util.stream.Collectors;

import org.junit.Test;
import org.omnaest.genomics.vcf.components.parser.VCFParser_4_3;
import org.omnaest.genomics.vcf.domain.VCFData;
import org.omnaest.genomics.vcf.domain.VCFRecord;
import org.omnaest.genomics.vcf.domain.VCFRecord.AdditionalInfo;
import org.omnaest.genomics.vcf.domain.VCFVersion;

/**
 * VCF 4.3 support.<br>
 * <br>
 * Rules, beside those of {@link VCFVersion42Test}:
 * <ul>
 * <li>Since VCF 4.3 a value may hold percent encoded characters: %3A (:), %3B (;), %3D (=), %25 (%), %2C (,), %0D, %0A and %09. For a file of version 4.3
 * or later {@link VCFRecord#parseInfo()} and the reads built on it ({@link VCFRecord#getInfo(AdditionalInfo)} and its kin) return the decoded value. The
 * value is decoded after the INFO text has been split, so an encoded semicolon or equals sign never splits a value.</li>
 * <li>{@link VCFRecord#getInfo()} without an argument stays the raw text of the file.</li>
 * </ul>
 */
public class VCFVersion43Test
{
    private VCFData read(String resource)
    {
        return VCFUtils.read()
                       .from(this.getClass()
                                 .getResourceAsStream(resource))
                       .parse();
    }

    @Test
    public void testVersionIsDetected() throws Exception
    {
        VCFData vcfData = this.read("/version43.vcf");
        assertEquals(VCFVersion.V4_3, vcfData.getMetaInfo()
                                             .getVersion());
        assertEquals("VCFv4.3", vcfData.getMetaInfo()
                                       .getFileFormat());
    }

    @Test
    public void testParserFactoryOfItsOwn() throws Exception
    {
        assertEquals(4.3, new VCFParser_4_3().getVersion(), 0.0001);
        assertTrue(new VCFParser_4_3().withHeaders(Arrays.asList("##fileformat=VCFv4.3"))
                                      .canHandle());
        assertEquals(false, new VCFParser_4_3().withHeaders(Arrays.asList("##fileformat=VCFv4.2"))
                                               .canHandle());
        assertEquals(false, new VCFParser_4_3().withHeaders(Arrays.asList("##fileformat=VCFv4.4"))
                                               .canHandle());
    }

    @Test
    public void testPercentEncodedInfoValueIsDecoded() throws Exception
    {
        List<VCFRecord> records = this.read("/version43.vcf")
                                      .getRecords()
                                      .collect(Collectors.toList());
        assertEquals(2, records.size());

        VCFRecord record = records.get(0);
        assertEquals("a;b=c,50%", record.parseInfo()
                                        .get("NOTE"));
        assertEquals("14", record.parseInfo()
                                 .get("DP"));
        assertEquals("14", record.getInfo(AdditionalInfo.DP));
        assertEquals(2, record.parseInfo()
                              .size());

        assertEquals("plain", records.get(1)
                                     .parseInfo()
                                     .get("NOTE"));
    }

    @Test
    public void testRawInfoStaysRaw() throws Exception
    {
        VCFRecord record = this.read("/version43.vcf")
                               .getRecords()
                               .findFirst()
                               .get();
        assertEquals("DP=14;NOTE=a%3Bb%3Dc%2C50%25", record.getInfo());
    }

    @Test
    public void testParseOnceDecodesToo() throws Exception
    {
        VCFRecord record = VCFUtils.read()
                                   .from(this.getClass()
                                             .getResourceAsStream("/version43.vcf"))
                                   .parseOnce()
                                   .findFirst()
                                   .get();
        assertEquals("a;b=c,50%", record.parseInfo()
                                        .get("NOTE"));
    }
}
