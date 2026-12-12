package org.omnaest.genomics.vcf.components.parser;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;
import java.util.stream.Stream;

import org.junit.Test;
import org.omnaest.genomics.vcf.VCFUtils;
import org.omnaest.genomics.vcf.domain.VCFVersion;

/**
 * The header lines that {@link AbstractVersionedVCFParserFactory.CommentFilter} keeps in the comments of a {@link VCFParser}.<br>
 * <br>
 * Rules:
 * <ul>
 * <li>A line <code>##key=value</code> is kept, if the key is one or more letters, digits, underscores, dots or hyphens. The specifications of VCF 4.1 to 4.5
 * name no character set for the key of a meta-information line, so this is the set this library chooses.</li>
 * <li>The value is everything after the first equals sign, so a value may hold more of them. The values of one key are in the order of the file.</li>
 * <li>Any other line is not kept: a key that is empty, or has a space or another character, a line with one hash only, and a line without an equals sign.</li>
 * <li>Every comment line, kept or not, is taken out of the lines that go on to the records, and every other line passes.</li>
 * <li>All of this holds for the versions 4.1 to 4.4, and for the {@link VCFParser_4_1.CommentFilter} subclass.</li>
 * </ul>
 */
public class CommentFilterTest
{
    private static Map<String, List<String>> commentsOf(String... lines)
    {
        AbstractVersionedVCFParserFactory.CommentFilter filter = new AbstractVersionedVCFParserFactory.CommentFilter();
        Stream.of(lines)
              .filter(filter)
              .collect(Collectors.toList());
        return filter.getCommentMap();
    }

    @Test
    public void testKeysWithUnderscoreDotAndHyphenAreKept() throws Exception
    {
        Map<String, List<String>> comments = commentsOf("##bcftools_viewVersion=1.9", "##x.y=dot", "##x-y=hyphen", "##a_b.c-d=all three", "##1000G=digits");

        assertEquals(Arrays.asList("1.9"), comments.get("bcftools_viewVersion"));
        assertEquals(Arrays.asList("dot"), comments.get("x.y"));
        assertEquals(Arrays.asList("hyphen"), comments.get("x-y"));
        assertEquals(Arrays.asList("all three"), comments.get("a_b.c-d"));
        assertEquals(Arrays.asList("digits"), comments.get("1000G"));
        assertEquals(5, comments.size());
    }

    @Test
    public void testKeysOfLettersAndDigitsAreStillKept() throws Exception
    {
        Map<String, List<String>> comments = commentsOf("##fileformat=VCFv4.2", "##fileDate=20090805", "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">",
                                                        "##contig=<ID=1,length=249250621>");

        assertEquals(Arrays.asList("VCFv4.2"), comments.get("fileformat"));
        assertEquals(Arrays.asList("20090805"), comments.get("fileDate"));
        assertEquals(Arrays.asList("<ID=DP,Number=1,Type=Integer,Description=\"d\">"), comments.get("INFO"));
        assertEquals(Arrays.asList("<ID=1,length=249250621>"), comments.get("contig"));
    }

    @Test
    public void testValueIsSplitAtTheFirstEqualsSign() throws Exception
    {
        Map<String, List<String>> comments = commentsOf("##key=a=b", "##key_2==leading", "##key.3=a=b=c=", "##key-4=");

        assertEquals(Arrays.asList("a=b"), comments.get("key"));
        assertEquals(Arrays.asList("=leading"), comments.get("key_2"));
        assertEquals(Arrays.asList("a=b=c="), comments.get("key.3"));
        assertEquals(Arrays.asList(""), comments.get("key-4"));
        assertEquals(4, comments.size());
    }

    @Test
    public void testValuesOfOneKeyAreInTheOrderOfTheFile() throws Exception
    {
        Map<String, List<String>> comments = commentsOf("##my_key=first", "##other=x", "##my_key=second", "##my_key=third");

        assertEquals(Arrays.asList("first", "second", "third"), comments.get("my_key"));
        assertEquals(Arrays.asList("x"), comments.get("other"));
    }

    @Test
    public void testLinesOfAnotherShapeAreNotKept() throws Exception
    {
        Map<String, List<String>> comments = commentsOf("##=empty key", "##my key=space", "##key:colon=colon", "##key", "#key=one hash", "###key=three hashes",
                                                        "#CHROM\tPOS\tID", "## ", "##");

        assertEquals(Collections.emptyMap(), comments);
        assertNull(comments.get("my key"));
    }

    @Test
    public void testCommentLinesAreTakenOutAndOtherLinesPass() throws Exception
    {
        AbstractVersionedVCFParserFactory.CommentFilter filter = new AbstractVersionedVCFParserFactory.CommentFilter();

        assertFalse(filter.test("##my_key=value"));
        assertFalse(filter.test("##not a header line"));
        assertFalse(filter.test("#CHROM\tPOS"));
        assertTrue(filter.test("1\t100\t.\tA\tC"));
        assertTrue(filter.test("a=b"));
        assertEquals(Arrays.asList("value"), filter.getCommentMap()
                                                   .get("my_key"));
    }

    @Test
    public void testSubclassOfVersion41KeepsTheSameKeys() throws Exception
    {
        VCFParser_4_1.CommentFilter filter = new VCFParser_4_1.CommentFilter();

        assertFalse(filter.test("##my_key.x-y=a=b"));
        assertFalse(filter.test("##my key=dropped"));

        assertEquals(Collections.singletonMap("my_key.x-y", Arrays.asList("a=b")), filter.getCommentMap());
    }

    @Test
    public void testParsersOfEveryVersionKeepTheKeys() throws Exception
    {
        for (VCFVersion version : new VCFVersion[] {VCFVersion.V4_1, VCFVersion.V4_2, VCFVersion.V4_3, VCFVersion.V4_4})
        {
            Stream<String> lines = Stream.of("##fileformat=" + version.getFileFormat(), "##source_program.name-1=a=b", "##dropped key=x",
                                             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO", "1\t100\t.\tA\tC\t.\tPASS\t.");
            VCFParser parser = VCFUtils.getParserManager()
                                       .getInstance(lines);

            // the comments are collected while the records are read
            assertEquals(version.name(), 1, parser.getRecords()
                                                  .count());
            Map<String, List<String>> comments = parser.getComments();

            assertEquals(version.name(), Arrays.asList(version.getFileFormat()), comments.get("fileformat"));
            assertEquals(version.name(), Arrays.asList("a=b"), comments.get("source_program.name-1"));
            assertFalse(version.name(), comments.containsKey("dropped key"));
            assertEquals(version.name(), 2, comments.size());
        }
    }
}
