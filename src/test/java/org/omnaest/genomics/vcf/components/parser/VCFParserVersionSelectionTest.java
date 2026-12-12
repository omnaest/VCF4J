package org.omnaest.genomics.vcf.components.parser;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.stream.Collectors;

import org.junit.Test;

/**
 * Which of the four parser factories handles a file, decided by its ##fileformat line.<br>
 * <br>
 * Rules:
 * <ul>
 * <li>VCFParser_4_2 and VCFParser_4_3 handle the files of their own version only.</li>
 * <li>VCFParser_4_1 handles VCF 4.1 and any older 4.x like VCFv4.0. VCFParser_4_4 handles VCF 4.4 and any newer 4.x like VCFv4.5 or VCFv4.10.</li>
 * <li>Exactly one parser handles any 4.x file, and none handles another major version or a file without a ##fileformat line.</li>
 * <li>The match ignores case and surrounding whitespace.</li>
 * <li>The version number of a parser, from getVersion(), is its version as a decimal number.</li>
 * </ul>
 */
public class VCFParserVersionSelectionTest
{
    private static List<VCFParserFactory> parsers()
    {
        return Arrays.asList(new VCFParser_4_1(), new VCFParser_4_2(), new VCFParser_4_3(), new VCFParser_4_4());
    }

    private static List<String> handlingParsers(String... headers)
    {
        return parsers().stream()
                        .filter(parser -> parser.withHeaders(Arrays.asList(headers))
                                                .canHandle())
                        .map(parser -> parser.getClass()
                                             .getSimpleName())
                        .collect(Collectors.toList());
    }

    @Test
    public void testParserOfAKnownVersionHandlesItsFilesOnly() throws Exception
    {
        assertEquals(Arrays.asList("VCFParser_4_1"), handlingParsers("##fileformat=VCFv4.1"));
        assertEquals(Arrays.asList("VCFParser_4_2"), handlingParsers("##fileformat=VCFv4.2"));
        assertEquals(Arrays.asList("VCFParser_4_3"), handlingParsers("##fileformat=VCFv4.3"));
        assertEquals(Arrays.asList("VCFParser_4_4"), handlingParsers("##fileformat=VCFv4.4"));
    }

    @Test
    public void testOlderVersionIsHandledByTheParserOf41() throws Exception
    {
        assertTrue(new VCFParser_4_1().withHeaders(Arrays.asList("##fileformat=VCFv4.0"))
                                      .canHandle());
        assertFalse(new VCFParser_4_2().withHeaders(Arrays.asList("##fileformat=VCFv4.0"))
                                       .canHandle());
        assertFalse(new VCFParser_4_3().withHeaders(Arrays.asList("##fileformat=VCFv4.0"))
                                       .canHandle());
        assertFalse(new VCFParser_4_4().withHeaders(Arrays.asList("##fileformat=VCFv4.0"))
                                       .canHandle());
    }

    @Test
    public void testNewerVersionIsHandledByTheParserOf44() throws Exception
    {
        assertTrue(new VCFParser_4_4().withHeaders(Arrays.asList("##fileformat=VCFv4.5"))
                                      .canHandle());
        assertFalse(new VCFParser_4_1().withHeaders(Arrays.asList("##fileformat=VCFv4.5"))
                                       .canHandle());
        assertFalse(new VCFParser_4_2().withHeaders(Arrays.asList("##fileformat=VCFv4.5"))
                                       .canHandle());
        assertFalse(new VCFParser_4_3().withHeaders(Arrays.asList("##fileformat=VCFv4.5"))
                                       .canHandle());
    }

    @Test
    public void testTwoDigitMinorIsHandledByTheParserOf44NotBy41() throws Exception
    {
        assertEquals(Arrays.asList("VCFParser_4_4"), handlingParsers("##fileformat=VCFv4.10"));
        assertEquals(Arrays.asList("VCFParser_4_4"), handlingParsers("##fileformat=VCFv4.11"));
    }

    @Test
    public void testExactlyOneParserHandlesAny4xFile() throws Exception
    {
        List<String> minors = new ArrayList<>();
        for (int minor = 0; minor <= 120; minor++)
        {
            minors.add(String.valueOf(minor));
        }
        minors.add("00");
        minors.add("04");
        minors.add("99999999999999999999");

        for (String minor : minors)
        {
            assertEquals("VCFv4." + minor, 1, handlingParsers("##fileformat=VCFv4." + minor).size());
        }
    }

    @Test
    public void testNoParserHandlesAnotherMajorVersion() throws Exception
    {
        assertEquals(0, handlingParsers("##fileformat=VCFv5.0").size());
        assertEquals(0, handlingParsers("##fileformat=VCFv3.3").size());
        assertEquals(0, handlingParsers("##fileformat=VCFv14.1").size());
    }

    @Test
    public void testNoParserHandlesAFileWithoutAFileFormatLine() throws Exception
    {
        assertEquals(0, handlingParsers().size());
        assertEquals(0, handlingParsers("##fileDate=20260101", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO").size());
        assertEquals(0, handlingParsers("##fileformat=").size());
        assertEquals(0, handlingParsers("##fileformat=unknown").size());
    }

    @Test
    public void testMatchIgnoresCaseAndWhitespace() throws Exception
    {
        assertEquals(Arrays.asList("VCFParser_4_2"), handlingParsers("##fileformat=VCFv4.2 "));
        assertEquals(Arrays.asList("VCFParser_4_3"), handlingParsers("##FILEFORMAT=vcfv4.3"));
        assertEquals(Arrays.asList("VCFParser_4_1"), handlingParsers("##fileformat=VCFv4.0\t"));
    }

    @Test
    public void testFileFormatLineMayBeAnywhereInTheHeader() throws Exception
    {
        assertEquals(Arrays.asList("VCFParser_4_3"), handlingParsers("##fileDate=20260101", "##fileformat=VCFv4.3", "##source=test"));
    }

    @Test
    public void testFirstFileFormatLineDecides() throws Exception
    {
        assertEquals(Arrays.asList("VCFParser_4_2"), handlingParsers("##fileformat=VCFv4.2", "##fileformat=VCFv4.3"));
    }

    @Test
    public void testVersionNumberOfTheParsers() throws Exception
    {
        assertEquals(4.1, new VCFParser_4_1().getVersion(), 0.0);
        assertEquals(4.2, new VCFParser_4_2().getVersion(), 0.0);
        assertEquals(4.3, new VCFParser_4_3().getVersion(), 0.0);
        assertEquals(4.4, new VCFParser_4_4().getVersion(), 0.0);
    }
}
