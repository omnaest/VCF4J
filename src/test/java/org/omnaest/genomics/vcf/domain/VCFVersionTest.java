package org.omnaest.genomics.vcf.domain;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotEquals;
import static org.junit.Assert.assertTrue;

import java.util.Optional;

import org.junit.Test;

/**
 * The mapping of a ##fileformat text to the version whose rules apply, at the boundary of the enum.<br>
 * <br>
 * Rules:
 * <ul>
 * <li>A known version maps to itself.</li>
 * <li>An older 4.x maps to the oldest known version, a newer 4.x to the newest known version.</li>
 * <li>The minor number compares as an integer: VCFv4.10 is newer than VCFv4.4 and is not VCFv4.1.</li>
 * <li>Another major version, text that is no fileformat value, null and blank map to nothing.</li>
 * <li>The match ignores case and surrounding whitespace.</li>
 * </ul>
 */
public class VCFVersionTest
{
    private static Optional<VCFVersion> resolve(String fileFormat)
    {
        return VCFVersion.resolve(fileFormat);
    }

    @Test
    public void testKnownVersionMapsToItself() throws Exception
    {
        assertEquals(Optional.of(VCFVersion.V4_1), resolve("VCFv4.1"));
        assertEquals(Optional.of(VCFVersion.V4_2), resolve("VCFv4.2"));
        assertEquals(Optional.of(VCFVersion.V4_3), resolve("VCFv4.3"));
        assertEquals(Optional.of(VCFVersion.V4_4), resolve("VCFv4.4"));
    }

    @Test
    public void testEveryVersionResolvesFromItsOwnFileFormat() throws Exception
    {
        for (VCFVersion version : VCFVersion.values())
        {
            assertEquals(version.name(), Optional.of(version), resolve(version.getFileFormat()));
        }
    }

    @Test
    public void testOlderVersionMapsToTheOldestKnownVersion() throws Exception
    {
        assertEquals(Optional.of(VCFVersion.V4_1), resolve("VCFv4.0"));
    }

    @Test
    public void testNewerVersionMapsToTheNewestKnownVersion() throws Exception
    {
        assertEquals(Optional.of(VCFVersion.V4_4), resolve("VCFv4.5"));
        assertEquals(Optional.of(VCFVersion.V4_4), resolve("VCFv4.9"));
        assertEquals(Optional.of(VCFVersion.V4_4), resolve("VCFv4.99"));
    }

    @Test
    public void testTwoDigitMinorIsNewerNotEqualToTheFirstDigit() throws Exception
    {
        assertEquals("4.10 is newer than 4.4", Optional.of(VCFVersion.V4_4), resolve("VCFv4.10"));
        assertNotEquals("4.10 is not 4.1", Optional.of(VCFVersion.V4_1), resolve("VCFv4.10"));
        assertEquals(Optional.of(VCFVersion.V4_4), resolve("VCFv4.100"));
        assertEquals("a minor beyond the integer range is newer than any known one", Optional.of(VCFVersion.V4_4), resolve("VCFv4.99999999999999999999"));
    }

    @Test
    public void testLeadingZerosOfTheMinorAreNumeric() throws Exception
    {
        assertEquals(Optional.of(VCFVersion.V4_2), resolve("VCFv4.02"));
    }

    @Test
    public void testOtherMajorVersionMapsToNothing() throws Exception
    {
        assertEquals(Optional.empty(), resolve("VCFv5.0"));
        assertEquals(Optional.empty(), resolve("VCFv3.3"));
        assertEquals(Optional.empty(), resolve("VCFv14.1"));
        assertEquals(Optional.empty(), resolve("VCFv99999999999999999999.1"));
    }

    @Test
    public void testTextThatIsNoFileFormatMapsToNothing() throws Exception
    {
        for (String text : new String[] {"VCFv4", "VCFv4.", "VCFv.1", "VCF4.1", "4.1", "VCFv4.1.2", "VCFv4.x", "VCFv-4.1", "VCFv4.1 beta", "##fileformat=VCFv4.1",
                "unknown"})
        {
            assertEquals(text, Optional.empty(), resolve(text));
        }
    }

    @Test
    public void testNullAndBlankMapToNothing() throws Exception
    {
        assertEquals(Optional.empty(), resolve(null));
        assertEquals(Optional.empty(), resolve(""));
        assertEquals(Optional.empty(), resolve("   "));
        assertEquals(Optional.empty(), resolve("\t\n"));
    }

    @Test
    public void testMatchIgnoresCase() throws Exception
    {
        assertEquals(Optional.of(VCFVersion.V4_2), resolve("vcfv4.2"));
        assertEquals(Optional.of(VCFVersion.V4_3), resolve("VCFV4.3"));
        assertEquals(Optional.of(VCFVersion.V4_4), resolve("vCfV4.5"));
    }

    @Test
    public void testMatchIgnoresSurroundingWhitespace() throws Exception
    {
        assertEquals(Optional.of(VCFVersion.V4_2), resolve("VCFv4.2 "));
        assertEquals(Optional.of(VCFVersion.V4_3), resolve(" \tVCFv4.3\t "));
        assertEquals(Optional.of(VCFVersion.V4_1), resolve("VCFv4.0\r"));
        assertEquals("whitespace inside is no fileformat value", Optional.empty(), resolve("VCFv 4.2"));
    }

    @Test
    public void testPercentEncodingStartsWithVersion43() throws Exception
    {
        assertFalse(VCFVersion.V4_1.isPercentEncoded());
        assertFalse(VCFVersion.V4_2.isPercentEncoded());
        assertTrue(VCFVersion.V4_3.isPercentEncoded());
        assertTrue(VCFVersion.V4_4.isPercentEncoded());
    }

    @Test
    public void testFallbackVersionsKeepThePercentEncodingOfTheirRules() throws Exception
    {
        assertFalse("4.0 is read with the rules of 4.1", resolve("VCFv4.0").get()
                                                                           .isPercentEncoded());
        assertTrue("4.5 is read with the rules of 4.4", resolve("VCFv4.5").get()
                                                                          .isPercentEncoded());
    }

    @Test
    public void testNumbersAndToken() throws Exception
    {
        assertEquals("VCFv4.1", VCFVersion.V4_1.getFileFormat());
        assertEquals("VCFv4.4", VCFVersion.V4_4.getFileFormat());
        assertEquals(4, VCFVersion.V4_3.getMajor());
        assertEquals(3, VCFVersion.V4_3.getMinor());
    }
}
