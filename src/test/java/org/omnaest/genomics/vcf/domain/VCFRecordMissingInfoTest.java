package org.omnaest.genomics.vcf.domain;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Map;

import org.junit.Test;
import org.omnaest.genomics.vcf.VCFUtils;
import org.omnaest.genomics.vcf.domain.VCFRecord.AdditionalInfo;

/**
 * The INFO column that is the missing value ".", for every version and for every read of a {@link VCFRecord} that is built on {@link VCFRecord#parseInfo()}.<br>
 * <br>
 * Rules:
 * <ul>
 * <li>An INFO column that is exactly "." has no keys: {@link VCFRecord#parseInfo()} is empty, and so is every read of it, for the versions 4.1 to 4.4 alike.</li>
 * <li>{@link VCFRecord#getInfo()} returns the column as it stands in the file, which is ".".</li>
 * <li>Only the column that is exactly "." is the missing value. It is not trimmed, and a "." next to other keys, or as the value of a key, is read as
 * written.</li>
 * </ul>
 */
public class VCFRecordMissingInfoTest
{
    private static final VCFVersion[] VERSIONS = {VCFVersion.V4_1, VCFVersion.V4_2, VCFVersion.V4_3, VCFVersion.V4_4};

    private static VCFRecord record(String info, VCFVersion version)
    {
        return new VCFRecord("1", "100", ".", "A", "C", ".", "PASS", info, "GT", Collections.singletonMap("NA00001", "0/1"), version);
    }

    @Test
    public void testSoleDotIsNoInfoForEveryVersion() throws Exception
    {
        for (VCFVersion version : VERSIONS)
        {
            VCFRecord record = record(".", version);

            assertEquals(version.name(), Collections.emptyMap(), record.parseInfo());
            assertEquals(version.name(), ".", record.getInfo());
        }
    }

    @Test
    public void testSoleDotIsNoInfoWithoutAVersion() throws Exception
    {
        VCFRecord record = new VCFRecord("1", "100", ".", "A", "C", ".", "PASS", ".", "GT", Collections.singletonMap("NA00001", "0/1"));

        assertEquals(Collections.emptyMap(), record.parseInfo());
        assertEquals(".", record.getInfo());
    }

    @Test
    public void testSoleDotIsNoInfoForEveryVersionOfAFile() throws Exception
    {
        for (VCFVersion version : VERSIONS)
        {
            String content = "##fileformat=" + version.getFileFormat() + "\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA00001\n"
                             + "1\t100\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n";

            VCFRecord record = VCFUtils.read()
                                       .from(content)
                                       .parse()
                                       .getRecords()
                                       .findFirst()
                                       .get();

            assertEquals(version.name(), Collections.emptyMap(), record.parseInfo());
            assertEquals(version.name(), ".", record.getInfo());
            assertFalse(version.name(), record.hasInfo(AdditionalInfo.DB));
        }
    }

    @Test
    public void testEveryReadBuiltOnTheInfoIsEmptyForTheSoleDot() throws Exception
    {
        for (VCFVersion version : VERSIONS)
        {
            VCFRecord record = record(".", version);

            for (AdditionalInfo additionalInfo : AdditionalInfo.values())
            {
                String message = version.name() + " " + additionalInfo;
                assertNull(message, record.getInfo(additionalInfo));
                assertFalse(message, record.getInfoValue(additionalInfo)
                                           .isPresent());
                assertFalse(message, record.getInfoExists(additionalInfo));
                assertFalse(message, record.hasInfo(additionalInfo));
                assertEquals(message, Collections.emptyList(), record.getInfoTokens(additionalInfo));
                assertEquals(message, Collections.emptyList(), record.getInfoTokens(additionalInfo, ','));
                assertFalse(message, record.getInfoTokensValue(additionalInfo, 0)
                                           .isPresent());
                assertEquals(message, 0, record.getInfoTokenGroups(additionalInfo)
                                               .count());
                assertEquals(message, 0, record.getInfoTokenGroups(additionalInfo, ';')
                                               .count());
                assertEquals(message, 0, record.getInfoTokenGroups(additionalInfo, ',', ':')
                                               .count());
            }
            assertNull(version.name(), record.getGene());
            assertFalse(version.name(), record.hasGene());
            assertEquals(version.name(), Collections.emptyMap(), record.getAnnotation());
            assertEquals(version.name(), Collections.emptyMap(), record.getLossOfFunctionPredictionInfo());
        }
    }

    @Test
    public void testOtherInfoColumnsAreStillRead() throws Exception
    {
        VCFRecord record = record("DB;DP=3;GENEINFO=BRCA1:672", VCFVersion.V4_2);

        assertEquals("3", record.getInfo(AdditionalInfo.DP));
        assertTrue(record.getInfoExists(AdditionalInfo.DB));
        assertEquals(Arrays.asList("BRCA1", "672"), record.getInfoTokens(AdditionalInfo.GENEINFO, ':'));
    }

    @Test
    public void testBlankAndNullInfoAreNoInfo() throws Exception
    {
        for (String info : new String[] {null, "", " "})
        {
            VCFRecord record = record(info, VCFVersion.V4_2);

            assertEquals("[" + info + "]", Collections.emptyMap(), record.parseInfo());
            assertEquals("[" + info + "]", info, record.getInfo());
        }
    }

    @Test
    public void testOnlyTheColumnThatIsExactlyADotIsTheMissingValue() throws Exception
    {
        // not trimmed: the column of the file is split at the tabs only, and the keys of an INFO column are not trimmed either
        Map<String, String> padded = record(" . ", VCFVersion.V4_2).parseInfo();
        assertEquals(Collections.singletonMap(" . ", null), padded);

        // a dot next to other keys is a key like any other, the key list is read as written
        assertEquals(Arrays.asList("DB", "."), new ArrayList<>(record("DB;.", VCFVersion.V4_2).parseInfo()
                                                                                              .keySet()));

        // a dot as the value of a key is a value
        VCFRecord withDotValue = record("AA=.", VCFVersion.V4_3);
        assertEquals(".", withDotValue.getInfo(AdditionalInfo.AA));
        assertEquals(Collections.singletonMap("AA", "."), withDotValue.parseInfo());

        // two dots are not the missing value
        assertEquals(Collections.singletonMap("..", null), record("..", VCFVersion.V4_2).parseInfo());
    }
}
