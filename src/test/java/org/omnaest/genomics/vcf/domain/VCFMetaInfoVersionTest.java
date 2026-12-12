package org.omnaest.genomics.vcf.domain;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;

import java.util.Collections;
import java.util.Map;

import org.junit.Test;
import org.omnaest.genomics.vcf.domain.VCFData.VCFMetaInfo;

/**
 * The default of {@link VCFMetaInfo#getVersion()}, which a custom implementation inherits.<br>
 * <br>
 * Rules:
 * <ul>
 * <li>It returns the version whose rules apply to {@link VCFMetaInfo#getFileFormat()}: V4_1 for VCFv4.0, V4_4 for VCFv4.5.</li>
 * <li>It returns null if the file format is absent or no VCF 4.x format.</li>
 * </ul>
 */
public class VCFMetaInfoVersionTest
{
    private static VCFMetaInfo metaInfo(String fileFormat)
    {
        return new VCFMetaInfo() {
            @Override
            public String getFileFormat()
            {
                return fileFormat;
            }

            @Override
            public String getFileDate()
            {
                return null;
            }

            @Override
            public String getReference()
            {
                return null;
            }

            @Override
            public String getParsedHumanReferenceGenome()
            {
                return null;
            }

            @Override
            public SampleInfos getSampleInfos()
            {
                return null;
            }

            @Override
            public Map<String, VCFFieldDefinition> getInfoFields()
            {
                return Collections.emptyMap();
            }

            @Override
            public Map<String, VCFFieldDefinition> getFormatFields()
            {
                return Collections.emptyMap();
            }
        };
    }

    @Test
    public void testVersionOfAKnownFileFormat() throws Exception
    {
        assertEquals(VCFVersion.V4_3, metaInfo("VCFv4.3").getVersion());
    }

    @Test
    public void testVersionOfAnOlderFileFormatIsTheOldestKnownVersion() throws Exception
    {
        assertEquals(VCFVersion.V4_1, metaInfo("VCFv4.0").getVersion());
    }

    @Test
    public void testVersionOfANewerFileFormatIsTheNewestKnownVersion() throws Exception
    {
        assertEquals(VCFVersion.V4_4, metaInfo("VCFv4.5").getVersion());
        assertEquals(VCFVersion.V4_4, metaInfo("VCFv4.10").getVersion());
    }

    @Test
    public void testVersionIsNullWithoutAFourXFileFormat() throws Exception
    {
        assertNull(metaInfo(null).getVersion());
        assertNull(metaInfo("").getVersion());
        assertNull(metaInfo("VCFv5.0").getVersion());
        assertNull(metaInfo("VCFv3.3").getVersion());
        assertNull(metaInfo("unknown").getVersion());
    }
}
