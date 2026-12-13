package org.omnaest.genomics.vcf;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertTrue;
import static org.junit.Assert.fail;

import java.io.File;
import java.io.StringWriter;
import java.nio.charset.CharacterCodingException;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;
import java.util.stream.Stream;

import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;
import org.omnaest.genomics.vcf.domain.VCFData;
import org.omnaest.genomics.vcf.domain.VCFRecord;
import org.omnaest.genomics.vcf.domain.VCFVersion;

/**
 * Rules of the writer, <code>VCFUtils.write(Stream&lt;VCFRecord&gt;)</code> and its <code>into(...)</code> methods, for the version of the data it writes. The
 * version of a record is the <code>VCFVersion</code> it was read with (<code>VCFData.VCFMetaInfo.getVersion()</code> of its file) or built with (the
 * <code>VCFRecord</code> constructor that takes a <code>VCFVersion</code>).<br>
 * <br>
 * Rules:
 * <ol>
 * <li>The output starts with the line <code>##fileformat=</code> followed by the file format of that version, for example <code>##fileformat=VCFv4.2</code>
 * for records of VCF 4.2. This holds for VCF 4.1, 4.2, 4.3 and 4.4. Today the writer always writes <code>VCFv4.3</code>.</li>
 * <li>Reading the output back gives the same version and the same values: the columns CHROM, POS, ID, REF, ALT, QUAL, FILTER and FORMAT, the INFO values of
 * <code>parseInfo()</code>, and the sample values of <code>parseSampleFields()</code> in column order. In VCF 4.1 and 4.2 a value may hold a literal percent
 * sequence like <code>a%3Ab</code>, which stays <code>a%3Ab</code>. Since VCF 4.3 values are percent encoded, so <code>a%3Ab</code> in a file of VCF 4.3 or
 * 4.4 is the value <code>a:b</code>, and it stays <code>a:b</code>.</li>
 * <li>A record built without a version (the constructor without a <code>VCFVersion</code>) declares none, and its values are the text it was built with. The
 * writer writes such records under a version the library reads, one of VCF 4.1 to 4.4; which one is not prescribed here. Reading the output back gives the
 * values the records were built with, including a value like <code>a%3Ab</code>. An empty stream is written the same way: the output names a version the
 * library reads and holds no record.</li>
 * <li>If the charset given to <code>into(File, Charset)</code> cannot encode a character of the output, the write fails with a
 * <code>java.nio.charset.CharacterCodingException</code>, which is an <code>IOException</code>, instead of writing a replacement character. Reason: a
 * replacement such as <code>?</code> changes the value silently, and nothing in the output shows it. With UTF-8, the charset of <code>into(File)</code>, such
 * a value is written and reads back unchanged.</li>
 * </ol>
 * Not covered by these rules: records of different versions in one write, files that declare another 4.x version such as VCFv4.0 or VCFv4.5, the sample names
 * of the header line, and the meta lines (<code>##INFO</code>, <code>##FORMAT</code> and others), which the writer does not write.
 */
public class VCFWriterVersionTest
{
    private static final List<VCFVersion> VERSIONS           = Arrays.asList(VCFVersion.V4_1, VCFVersion.V4_2, VCFVersion.V4_3, VCFVersion.V4_4);

    private static final String           COLUMN_LINE        = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1";

    /** the text of an accented letter, as an escape so that the encoding of this source file does not matter */
    private static final String           CAFE               = "caf\u00e9";

    @Rule
    public TemporaryFolder                folder             = new TemporaryFolder();

    private static String fileOf(VCFVersion version, String info, String sample)
    {
        return "##fileformat=" + fileFormatOf(version) + "\n" + COLUMN_LINE + "\n" + "1\t100\trs1\tA\tT\t50\tPASS\t" + info + "\tGT:NT\t" + sample + "\n";
    }

    /** spelled out here and not taken from the library, so that the rule is not read from the code under test */
    private static String fileFormatOf(VCFVersion version)
    {
        switch (version)
        {
            case V4_1:
                return "VCFv4.1";
            case V4_2:
                return "VCFv4.2";
            case V4_3:
                return "VCFv4.3";
            case V4_4:
                return "VCFv4.4";
            default:
                throw new IllegalArgumentException(String.valueOf(version));
        }
    }

    private static VCFData read(String content)
    {
        return VCFUtils.read()
                       .from(content)
                       .parse();
    }

    private static List<VCFRecord> recordsOf(VCFData data)
    {
        return data.getRecords()
                   .collect(Collectors.toList());
    }

    private static String write(Stream<VCFRecord> records) throws Exception
    {
        StringWriter writer = new StringWriter();
        VCFUtils.write(records)
                .into(writer);
        return writer.toString();
    }

    private static List<String> columnsOf(VCFRecord record)
    {
        return Arrays.asList(record.getChromosome(), record.getPosition(), record.getId(), record.getReference(), record.getAlternativeAlleles(),
                             record.getQuality(), record.getFilter(), record.getFormat());
    }

    /** the parsed sample values in the order of the sample columns, without the sample names, which are not covered */
    private static List<Map<String, String>> sampleValuesOf(VCFRecord record)
    {
        return new ArrayList<>(record.parseSampleFields()
                                     .get()
                                     .values());
    }

    @Test
    public void theHeaderNamesTheVersionOfTheRecords() throws Exception
    {
        for (VCFVersion version : VERSIONS)
        {
            VCFData data = read(fileOf(version, "DP=3", "0/1:x"));

            String written = write(data.getRecords());

            String firstLine = written.split("\\R", 2)[0];
            assertEquals("first line of the output for " + version, "##fileformat=" + fileFormatOf(version), firstLine);
        }
    }

    @Test
    public void aRoundTripKeepsTheVersionAndTheValues() throws Exception
    {
        for (VCFVersion version : VERSIONS)
        {
            String expectedValue = version == VCFVersion.V4_3 || version == VCFVersion.V4_4 ? "a:b" : "a%3Ab";

            VCFData original = read(fileOf(version, "X=a%3Ab;DP=3", "0/1:a%3Ab"));
            VCFRecord before = recordsOf(original).get(0);
            assertEquals("value X of the original for " + version, expectedValue, before.parseInfo()
                                                                                       .get("X"));
            assertEquals("value NT of the original for " + version, expectedValue, sampleValuesOf(before).get(0)
                                                                                                          .get("NT"));

            String written = write(original.getRecords());
            VCFData readBack = read(written);
            List<VCFRecord> records = recordsOf(readBack);
            assertEquals("number of records read back for " + version, 1, records.size());
            VCFRecord after = records.get(0);

            assertEquals("version read back for " + version, version, readBack.getMetaInfo()
                                                                              .getVersion());
            assertEquals("columns for " + version, columnsOf(before), columnsOf(after));
            assertEquals("INFO values for " + version, before.parseInfo(), after.parseInfo());
            assertEquals("sample values for " + version, sampleValuesOf(before), sampleValuesOf(after));
            assertEquals("value X read back for " + version, expectedValue, after.parseInfo()
                                                                                 .get("X"));
            assertEquals("value NT read back for " + version, expectedValue, sampleValuesOf(after).get(0)
                                                                                                  .get("NT"));
        }
    }

    @Test
    public void recordsWithoutAVersionAreWrittenUnderAReadableVersionAndKeepTheirValues() throws Exception
    {
        Map<String, String> sampleFields = new LinkedHashMap<>();
        sampleFields.put("S1", "0/1:a%3Ab");
        VCFRecord record = new VCFRecord("1", "100", "rs1", "A", "T", "50", "PASS", "X=a%3Ab;Y=50%", "GT:NT", sampleFields);

        String written = write(Stream.of(record));

        VCFData readBack = read(written);
        VCFVersion version = readBack.getMetaInfo()
                                     .getVersion();
        assertNotNull("version of the output for a record without a version", version);
        assertTrue("version of the output for a record without a version is one of 4.1 to 4.4: " + version, VERSIONS.contains(version));
        List<VCFRecord> records = recordsOf(readBack);
        assertEquals("number of records read back under " + version, 1, records.size());
        VCFRecord after = records.get(0);
        assertEquals("value X under " + version, "a%3Ab", after.parseInfo()
                                                              .get("X"));
        assertEquals("value Y under " + version, "50%", after.parseInfo()
                                                             .get("Y"));
        assertEquals("value NT under " + version, "a%3Ab", sampleValuesOf(after).get(0)
                                                                                .get("NT"));
    }

    @Test
    public void anEmptyStreamIsWrittenUnderAReadableVersion() throws Exception
    {
        String written = write(Stream.empty());

        VCFData readBack = read(written);
        VCFVersion version = readBack.getMetaInfo()
                                     .getVersion();
        assertNotNull("version of the output for an empty stream", version);
        assertTrue("version of the output for an empty stream is one of 4.1 to 4.4: " + version, VERSIONS.contains(version));
        assertEquals("number of records read back under " + version, 0, recordsOf(readBack).size());
    }

    @Test
    public void aCharacterTheCharsetCannotEncodeFailsTheWrite() throws Exception
    {
        VCFRecord record = this.recordWithAccent();
        File file = new File(this.folder.getRoot(), "ascii.vcf");

        try
        {
            VCFUtils.write(Stream.of(record))
                    .into(file, StandardCharsets.US_ASCII);
            fail("a value with " + CAFE + " must not be written with US_ASCII for VCF 4.2");
        }
        catch (CharacterCodingException e)
        {
            // expected: a CharacterCodingException is an IOException
        }
    }

    @Test
    public void withUtf8SuchAValueReadsBackUnchanged() throws Exception
    {
        VCFRecord record = this.recordWithAccent();
        File file = new File(this.folder.getRoot(), "utf8.vcf");

        VCFUtils.write(Stream.of(record))
                .into(file);

        VCFData readBack = VCFUtils.read()
                                   .from(file)
                                   .parse();
        List<VCFRecord> records = recordsOf(readBack);
        assertEquals("number of records read back from the UTF-8 file", 1, records.size());
        assertEquals("value X read back from the UTF-8 file", CAFE, records.get(0)
                                                                          .parseInfo()
                                                                          .get("X"));
    }

    private VCFRecord recordWithAccent()
    {
        Map<String, String> sampleFields = new LinkedHashMap<>();
        sampleFields.put("S1", "0/1:x");
        return new VCFRecord("1", "100", "rs1", "A", "T", "50", "PASS", "X=" + CAFE, "GT:NT", sampleFields, VCFVersion.V4_2);
    }
}
