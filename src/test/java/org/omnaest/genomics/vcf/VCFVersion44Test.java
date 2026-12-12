package org.omnaest.genomics.vcf;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.stream.Collectors;

import org.junit.Test;
import org.omnaest.genomics.vcf.components.parser.VCFParser_4_4;
import org.omnaest.genomics.vcf.domain.VCFData;
import org.omnaest.genomics.vcf.domain.VCFRecord;
import org.omnaest.genomics.vcf.domain.VCFRecord.AdditionalInfo;
import org.omnaest.genomics.vcf.domain.VCFVersion;

/**
 * VCF 4.4 support, which is mostly about structural variants.<br>
 * <br>
 * Rules, beside those of {@link VCFVersion42Test} and {@link VCFVersion43Test}:
 * <ul>
 * <li>{@link VCFRecord#getAlternativeAlleleList()} returns the alternative alleles of the ALT column one by one, in their order. The missing value "." gives
 * an empty list. It works for a record of every version.</li>
 * <li>{@link VCFRecord#hasSymbolicAlternativeAllele()} is true, if at least one alternative allele is a symbolic allele in angle brackets like
 * &lt;DEL&gt; or &lt;DUP:TANDEM&gt;.</li>
 * <li>{@link AdditionalInfo} knows the structural variant keys SVLEN and SVCLAIM.</li>
 * <li>Percent encoded INFO values are decoded as in VCF 4.3.</li>
 * </ul>
 */
public class VCFVersion44Test
{
    private VCFData read(String resource)
    {
        return VCFUtils.read()
                       .from(this.getClass()
                                 .getResourceAsStream(resource))
                       .parse();
    }

    private List<VCFRecord> records()
    {
        return this.read("/version44.vcf")
                   .getRecords()
                   .collect(Collectors.toList());
    }

    @Test
    public void testVersionIsDetected() throws Exception
    {
        VCFData vcfData = this.read("/version44.vcf");
        assertEquals(VCFVersion.V4_4, vcfData.getMetaInfo()
                                             .getVersion());
        assertEquals("VCFv4.4", vcfData.getMetaInfo()
                                       .getFileFormat());
        assertEquals("A", vcfData.getMetaInfo()
                                 .getInfoFields()
                                 .get("SVLEN")
                                 .getNumber());
    }

    @Test
    public void testParserFactoryOfItsOwn() throws Exception
    {
        assertEquals(4.4, new VCFParser_4_4().getVersion(), 0.0001);
        assertTrue(new VCFParser_4_4().withHeaders(Arrays.asList("##fileformat=VCFv4.4"))
                                      .canHandle());
        assertEquals(false, new VCFParser_4_4().withHeaders(Arrays.asList("##fileformat=VCFv4.3"))
                                               .canHandle());
    }

    @Test
    public void testStructuralVariantInfo() throws Exception
    {
        List<VCFRecord> records = this.records();
        assertEquals(4, records.size());

        assertEquals("DJ", records.get(0)
                                  .getInfoValue(AdditionalInfo.SVCLAIM)
                                  .get());
        assertEquals("50", records.get(0)
                                  .getInfo(AdditionalInfo.SVLEN));
        assertEquals(".,120", records.get(1)
                                     .getInfo(AdditionalInfo.SVLEN));
        assertFalse(records.get(2)
                           .getInfoExists(AdditionalInfo.SVCLAIM));
    }

    @Test
    public void testAlternativeAlleleList() throws Exception
    {
        List<VCFRecord> records = this.records();
        assertEquals(Arrays.asList("<DEL>"), records.get(0)
                                                    .getAlternativeAlleleList());
        assertEquals(Arrays.asList("G", "<DUP:TANDEM>"), records.get(1)
                                                                .getAlternativeAlleleList());
        assertEquals(Arrays.asList("T"), records.get(2)
                                                .getAlternativeAlleleList());
        assertEquals(Collections.emptyList(), records.get(3)
                                                     .getAlternativeAlleleList());
    }

    @Test
    public void testSymbolicAlternativeAllele() throws Exception
    {
        List<VCFRecord> records = this.records();
        assertTrue(records.get(0)
                          .hasSymbolicAlternativeAllele());
        assertTrue(records.get(1)
                          .hasSymbolicAlternativeAllele());
        assertFalse(records.get(2)
                           .hasSymbolicAlternativeAllele());
        assertFalse(records.get(3)
                           .hasSymbolicAlternativeAllele());
    }

    @Test
    public void testAlternativeAlleleListOfAnOlderFile() throws Exception
    {
        VCFRecord record = this.read("/version42.vcf")
                               .getRecords()
                               .skip(1)
                               .findFirst()
                               .get();
        assertEquals(Arrays.asList("A", "C"), record.getAlternativeAlleleList());
        assertFalse(record.hasSymbolicAlternativeAllele());
    }

    @Test
    public void testPercentEncodedInfoValueIsDecoded() throws Exception
    {
        assertEquals("x=y", this.records()
                                .get(0)
                                .parseInfo()
                                .get("NOTE"));
    }
}
