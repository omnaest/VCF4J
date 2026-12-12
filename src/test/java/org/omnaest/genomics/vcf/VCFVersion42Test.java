package org.omnaest.genomics.vcf;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;

import org.junit.Test;
import org.omnaest.genomics.vcf.components.VCFParserManager.NoParserAvailableException;
import org.omnaest.genomics.vcf.components.parser.VCFParser_4_2;
import org.omnaest.genomics.vcf.domain.VCFData;
import org.omnaest.genomics.vcf.domain.VCFFieldDefinition;
import org.omnaest.genomics.vcf.domain.VCFRecord;
import org.omnaest.genomics.vcf.domain.VCFRecord.AdditionalInfo;
import org.omnaest.genomics.vcf.domain.VCFVersion;

/**
 * VCF 4.2 support, and the parts every version shares.<br>
 * <br>
 * Rules:
 * <ul>
 * <li>{@link VCFData.VCFMetaInfo#getVersion()} returns the {@link VCFVersion} whose rules the file was read with: the version the fileformat line of the file
 * names (V4_1, V4_2, V4_3 or V4_4), for an older VCF 4.x like VCFv4.0 the oldest version V4_1, and for a newer VCF 4.x like VCFv4.5 the newest version V4_4.
 * A file of another major version, like VCFv5.0 or VCFv3.3, is refused with a {@link NoParserAvailableException}. See {@link VCFVersionFallbackTest}.</li>
 * <li>Each version has a parser factory of its own beside VCFParser_4_1 (VCFParser_4_2, VCFParser_4_3, VCFParser_4_4), with a public constructor without
 * arguments and its version number from getVersion(). The parser of 4.2 and the parser of 4.3 handle the files of that version only. The parser of 4.1
 * also handles the older 4.x files, and the parser of 4.4 also the newer 4.x files, so exactly one parser handles any 4.x file.</li>
 * <li>{@link VCFData.VCFMetaInfo#getInfoFields()} and {@link VCFData.VCFMetaInfo#getFormatFields()} return the ##INFO and ##FORMAT lines of the header as
 * {@link VCFFieldDefinition}s by their ID, in the order of the file, for a file of every version. Number and Type are the texts of the file ("1", "A", "R",
 * "G", ".", "0"; "Integer", "Flag", ...). The description is the text between the quotes, which may hold commas.</li>
 * <li>Before VCF 4.3 a percent sign in an INFO value has no special meaning and stays as it is.</li>
 * </ul>
 */
public class VCFVersion42Test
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
        VCFData vcfData = this.read("/version42.vcf");
        assertEquals(VCFVersion.V4_2, vcfData.getMetaInfo()
                                             .getVersion());
        assertEquals("VCFv4.2", vcfData.getMetaInfo()
                                       .getFileFormat());
    }

    @Test
    public void testOlderFileKeepsItsVersion() throws Exception
    {
        assertEquals(VCFVersion.V4_1, this.read("/example.vcf")
                                          .getMetaInfo()
                                          .getVersion());
    }

    @Test
    public void testParserFactoryOfItsOwn() throws Exception
    {
        assertEquals(4.2, new VCFParser_4_2().getVersion(), 0.0001);
        assertTrue(new VCFParser_4_2().withHeaders(Arrays.asList("##fileformat=VCFv4.2"))
                                      .canHandle());
        assertEquals(false, new VCFParser_4_2().withHeaders(Arrays.asList("##fileformat=VCFv4.1"))
                                               .canHandle());
        assertEquals(false, new VCFParser_4_2().withHeaders(Arrays.asList("##fileformat=VCFv4.3"))
                                               .canHandle());
    }

    @Test(expected = NoParserAvailableException.class)
    public void testUnknownVersionIsRefused() throws Exception
    {
        VCFUtils.read()
                .from("##fileformat=VCFv5.0\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n20\t1\t.\tA\tC\t.\t.\t.\n")
                .parse();
    }

    @Test
    public void testInfoFieldDefinitions() throws Exception
    {
        Map<String, VCFFieldDefinition> infoFields = this.read("/version42.vcf")
                                                         .getMetaInfo()
                                                         .getInfoFields();
        assertEquals(Arrays.asList("DP", "AD", "AF", "DB", "NOTE"), new ArrayList<>(infoFields.keySet()));

        VCFFieldDefinition alleleDepth = infoFields.get("AD");
        assertEquals("AD", alleleDepth.getId());
        assertEquals("R", alleleDepth.getNumber());
        assertEquals("Integer", alleleDepth.getType());
        assertEquals("Total read depth for each allele, reference first", alleleDepth.getDescription());

        assertEquals("A", infoFields.get("AF")
                                    .getNumber());
        assertEquals("0", infoFields.get("DB")
                                    .getNumber());
        assertEquals("Flag", infoFields.get("DB")
                                       .getType());
    }

    @Test
    public void testFormatFieldDefinitions() throws Exception
    {
        Map<String, VCFFieldDefinition> formatFields = this.read("/version42.vcf")
                                                           .getMetaInfo()
                                                           .getFormatFields();
        assertEquals(Arrays.asList("GT", "AD"), new ArrayList<>(formatFields.keySet()));
        assertEquals("1", formatFields.get("GT")
                                      .getNumber());
        assertEquals("String", formatFields.get("GT")
                                           .getType());
        assertEquals("Genotype", formatFields.get("GT")
                                             .getDescription());
        assertEquals("R", formatFields.get("AD")
                                      .getNumber());
    }

    @Test
    public void testFieldDefinitionsOfAnOlderFile() throws Exception
    {
        VCFData vcfData = this.read("/example.vcf");
        assertEquals(Arrays.asList("NS", "DP", "AF", "AA", "DB", "H2"), new ArrayList<>(vcfData.getMetaInfo()
                                                                                               .getInfoFields()
                                                                                               .keySet()));
        assertEquals(Arrays.asList("GT", "GQ", "DP", "HQ"), new ArrayList<>(vcfData.getMetaInfo()
                                                                                   .getFormatFields()
                                                                                   .keySet()));
        assertEquals("2", vcfData.getMetaInfo()
                                 .getFormatFields()
                                 .get("HQ")
                                 .getNumber());
    }

    @Test
    public void testRecords() throws Exception
    {
        List<VCFRecord> records = this.read("/version42.vcf")
                                      .getRecords()
                                      .collect(Collectors.toList());
        assertEquals(2, records.size());
        assertEquals("14370", records.get(0)
                                     .getPosition());
        assertEquals("14", records.get(0)
                                  .getInfo(AdditionalInfo.DP));
        assertEquals("A,C", records.get(1)
                                   .getAlternativeAlleles());
    }

    @Test
    public void testPercentIsNotDecodedBeforeVersion43() throws Exception
    {
        VCFRecord record = this.read("/version42.vcf")
                               .getRecords()
                               .findFirst()
                               .get();
        assertEquals("50%25", record.parseInfo()
                                    .get("NOTE"));
    }
}
