package org.omnaest.genomics.vcf;

import static org.junit.Assert.assertArrayEquals;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;

import java.io.File;
import java.io.IOException;
import java.io.StringWriter;
import java.nio.charset.CharacterCodingException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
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
 * Rules of the writer, <code>VCFUtils.write(Stream&lt;VCFRecord&gt;)</code> and its <code>into(...)</code> methods, beyond those of
 * {@link VCFWriterVersionTest}: what a failed or refused write leaves behind, which handles it closes, and what it does with records of different versions.
 * All of them go through the public <code>write</code>, <code>into</code> and <code>read</code> methods, with real files in a temporary folder.
 * <ol>
 * <li>A write into a file that fails, for any reason, leaves the file system as it was: no file where there was none, the old bytes where there was one, and
 * no other file in the directory. The file is not held open afterwards.</li>
 * <li>A write into a <code>Writer</code> closes the writer, whether it succeeds or fails.</li>
 * <li>The records of one write declare one version. The header names the version of the first record, or VCF 4.2 if it declares none or there is no record.
 * A later record that declares another version is refused with an <code>IllegalArgumentException</code> that names both versions. Records that declare none
 * follow the header and are written as they are.</li>
 * <li>A file of VCF 4.0 is written as VCF 4.1 and one of VCF 4.5 as VCF 4.4, the versions whose rules the library read them with.</li>
 * </ol>
 */
public class VCFWriterSafetyTest
{
    private static final String CAFE         = "caf\u00e9";

    /** enough records that the part before the last one is larger than any buffer between the writer and the file */
    private static final int    RECORD_COUNT = 401;

    private static final String OLD_CONTENT  = "this is the previous content of the target, longer than any file written in the tests of this class\n"
                                               + "second line of the previous content\n";

    @Rule
    public TemporaryFolder      folder       = new TemporaryFolder();

    private static VCFRecord record(String id, String info, VCFVersion version)
    {
        Map<String, String> sampleFields = new LinkedHashMap<>();
        sampleFields.put("S1", "0/1:x");
        return version == null ? new VCFRecord("1", "100", id, "A", "T", "50", "PASS", info, "GT:NT", sampleFields)
                : new VCFRecord("1", "100", id, "A", "T", "50", "PASS", info, "GT:NT", sampleFields, version);
    }

    /** VCF 4.2 records, of which only the last holds a character US-ASCII cannot encode */
    private static List<VCFRecord> recordsWithAnUnencodableLastRecord()
    {
        List<VCFRecord> records = new ArrayList<>();
        for (int ii = 0; ii < RECORD_COUNT - 1; ii++)
        {
            records.add(record("rs" + ii, "X=value" + ii, VCFVersion.V4_2));
        }
        records.add(record("rsLast", "X=" + CAFE, VCFVersion.V4_2));
        return records;
    }

    private static List<VCFRecord> mixedVersionRecords(VCFVersion first, VCFVersion second)
    {
        return Arrays.asList(record("rs1", "X=a", first), record("rs2", "X=b", second));
    }

    private static String write(List<VCFRecord> records) throws IOException
    {
        StringWriter writer = new StringWriter();
        VCFUtils.write(records.stream())
                .into(writer);
        return writer.toString();
    }

    private static String firstLineOf(String content)
    {
        return content.split("\\R", 2)[0];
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

    private static String fileOf(String fileFormat, String info)
    {
        return "##fileformat=" + fileFormat + "\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n1\t100\trs1\tA\tT\t50\tPASS\t" + info + "\tGT:NT\t0/1:x\n";
    }

    private List<String> namesInFolder()
    {
        String[] names = this.folder.getRoot()
                                    .list();
        assertNotNull(names);
        List<String> list = new ArrayList<>(Arrays.asList(names));
        Collections.sort(list);
        return list;
    }

    private File targetWithOldContent() throws IOException
    {
        File target = new File(this.folder.getRoot(), "target.vcf");
        Files.write(target.toPath(), OLD_CONTENT.getBytes(StandardCharsets.UTF_8));
        return target;
    }

    private static void assertDeletable(File file) throws IOException
    {
        Files.delete(file.toPath());
        assertFalse("file " + file + " is gone after the delete", file.exists());
    }

    /** a {@link StringWriter} that records its close and can be made to fail on a write */
    private static class RecordingWriter extends StringWriter
    {
        private final int succeedingWrites;
        private int       writes;
        private boolean   closed;

        RecordingWriter(int succeedingWrites)
        {
            this.succeedingWrites = succeedingWrites;
        }

        @Override
        public void write(String str)
        {
            this.writes++;
            if (this.writes > this.succeedingWrites)
            {
                throw new IllegalStateException("the writer fails on write number " + this.writes);
            }
            super.write(str);
        }

        @Override
        public void close() throws IOException
        {
            this.closed = true;
            super.close();
        }
    }

    // ------------------------------------------------------------------ failed write into a file

    @Test
    public void aFailedWriteIntoANewFileLeavesNoFileAtAll() throws Exception
    {
        File file = new File(this.folder.getRoot(), "ascii.vcf");

        assertThrows(CharacterCodingException.class, () -> VCFUtils.write(recordsWithAnUnencodableLastRecord().stream())
                                                                   .into(file, StandardCharsets.US_ASCII));

        assertEquals("the directory after the failed write", Collections.emptyList(), this.namesInFolder());
    }

    @Test
    public void aFailedWriteKeepsAnExistingTargetAndHoldsNoHandleOnIt() throws Exception
    {
        File target = this.targetWithOldContent();

        assertThrows(CharacterCodingException.class, () -> VCFUtils.write(recordsWithAnUnencodableLastRecord().stream())
                                                                   .into(target, StandardCharsets.US_ASCII));

        assertEquals("the directory after the failed write", Collections.singletonList("target.vcf"), this.namesInFolder());
        assertArrayEquals("bytes of the target after the failed write", OLD_CONTENT.getBytes(StandardCharsets.UTF_8), Files.readAllBytes(target.toPath()));
        assertDeletable(target);
        assertEquals("the directory after the delete", Collections.emptyList(), this.namesInFolder());
    }

    @Test
    public void aTargetThatCannotBeReplacedFailsTheWriteAndLeavesNothingBehind() throws Exception
    {
        File target = this.folder.newFolder("target.vcf");
        File inner = new File(target, "inner.txt");
        Files.write(inner.toPath(), OLD_CONTENT.getBytes(StandardCharsets.UTF_8));

        assertThrows(IOException.class, () -> VCFUtils.write(Stream.of(record("rs1", "X=a", VCFVersion.V4_2)))
                                                      .into(target));

        assertEquals("the directory after the failed write", Collections.singletonList("target.vcf"), this.namesInFolder());
        assertTrue("the target is still a directory", target.isDirectory());
        assertArrayEquals("bytes of the file inside the directory", OLD_CONTENT.getBytes(StandardCharsets.UTF_8), Files.readAllBytes(inner.toPath()));
    }

    // ------------------------------------------------------------------ successful write into a file

    @Test
    public void aSuccessfulWriteReplacesALongerExistingTargetCompletelyAndLeavesNoTemporaryFile() throws Exception
    {
        File target = this.targetWithOldContent();
        List<VCFRecord> records = Arrays.asList(record("rs1", "X=a", VCFVersion.V4_2));
        byte[] expected = write(records).getBytes(StandardCharsets.UTF_8);
        assertTrue("the old content is longer than the new one", OLD_CONTENT.length() > expected.length);

        VCFUtils.write(records.stream())
                .into(target);

        assertArrayEquals("bytes of the target", expected, Files.readAllBytes(target.toPath()));
        assertEquals("the directory after the write", Collections.singletonList("target.vcf"), this.namesInFolder());
        VCFData readBack = VCFUtils.read()
                                   .from(target)
                                   .parse();
        assertEquals(VCFVersion.V4_2, readBack.getMetaInfo()
                                              .getVersion());
        assertEquals(1, recordsOf(readBack).size());
    }

    @Test
    public void aSuccessfulWriteWithAnotherCharsetEncodesWithIt() throws Exception
    {
        File target = new File(this.folder.getRoot(), "latin1.vcf");

        VCFUtils.write(Stream.of(record("rs1", "X=" + CAFE, VCFVersion.V4_2)))
                .into(target, StandardCharsets.ISO_8859_1);

        String text = new String(Files.readAllBytes(target.toPath()), StandardCharsets.ISO_8859_1);
        assertTrue("the accented letter as one ISO-8859-1 byte: " + text, text.contains("X=" + CAFE + "\t"));
        assertEquals(Collections.singletonList("latin1.vcf"), this.namesInFolder());
    }

    // ------------------------------------------------------------------ the writer given to into(Writer)

    @Test
    public void intoWriterClosesTheWriterWhenAWriteFails() throws Exception
    {
        RecordingWriter writer = new RecordingWriter(2);

        assertThrows(IllegalStateException.class, () -> VCFUtils.write(Stream.of(record("rs1", "X=a", VCFVersion.V4_2)))
                                                                .into(writer));

        assertTrue("the writer is closed after the failed write", writer.closed);
    }

    @Test
    public void intoWriterClosesTheWriterWhenTheStreamIsRefused() throws Exception
    {
        RecordingWriter writer = new RecordingWriter(Integer.MAX_VALUE);

        assertThrows(IllegalArgumentException.class, () -> VCFUtils.write(mixedVersionRecords(VCFVersion.V4_3, VCFVersion.V4_2).stream())
                                                                   .into(writer));

        assertTrue("the writer is closed after the refusal", writer.closed);
        assertTrue("the writer holds the header written before the refusal: " + writer, writer.toString()
                                                                                              .startsWith("##fileformat=VCFv4.3\n"));
        assertTrue("the writer holds the record written before the refusal: " + writer, writer.toString()
                                                                                              .contains("\trs1\t"));
        assertFalse("the writer holds no record of the refused version: " + writer, writer.toString()
                                                                                          .contains("\trs2\t"));
    }

    @Test
    public void intoWriterClosesTheWriterAfterASuccessfulWrite() throws Exception
    {
        RecordingWriter writer = new RecordingWriter(Integer.MAX_VALUE);

        VCFUtils.write(Stream.of(record("rs1", "X=a", VCFVersion.V4_2)))
                .into(writer);

        assertTrue("the writer is closed after the write", writer.closed);
    }

    // ------------------------------------------------------------------ records of different versions

    @Test
    public void aStreamOfVersion43ThenVersion42IsRefusedWithBothVersions() throws Exception
    {
        IllegalArgumentException exception = assertThrows(IllegalArgumentException.class, () -> write(mixedVersionRecords(VCFVersion.V4_3, VCFVersion.V4_2)));

        assertTrue(exception.getMessage(), exception.getMessage()
                                                    .contains("VCFv4.3"));
        assertTrue(exception.getMessage(), exception.getMessage()
                                                    .contains("VCFv4.2"));
    }

    @Test
    public void aStreamOfVersion42ThenVersion43IsRefusedWithBothVersions() throws Exception
    {
        IllegalArgumentException exception = assertThrows(IllegalArgumentException.class, () -> write(mixedVersionRecords(VCFVersion.V4_2, VCFVersion.V4_3)));

        assertTrue(exception.getMessage(), exception.getMessage()
                                                    .contains("VCFv4.3"));
        assertTrue(exception.getMessage(), exception.getMessage()
                                                    .contains("VCFv4.2"));
    }

    @Test
    public void aLaterRecordOfAnotherVersionIsRefusedAlsoAfterSeveralRecordsOfTheFirstVersion() throws Exception
    {
        List<VCFRecord> records = Arrays.asList(record("rs1", "X=a", VCFVersion.V4_4), record("rs2", "X=b", null), record("rs3", "X=c", VCFVersion.V4_4),
                                                record("rs4", "X=d", VCFVersion.V4_1));

        IllegalArgumentException exception = assertThrows(IllegalArgumentException.class, () -> write(records));

        assertTrue(exception.getMessage(), exception.getMessage()
                                                    .contains("VCFv4.4"));
        assertTrue(exception.getMessage(), exception.getMessage()
                                                    .contains("VCFv4.1"));
    }

    @Test
    public void aRefusedStreamIntoANewFileLeavesNoFile() throws Exception
    {
        File file = new File(this.folder.getRoot(), "mixed.vcf");

        assertThrows(IllegalArgumentException.class, () -> VCFUtils.write(mixedVersionRecords(VCFVersion.V4_3, VCFVersion.V4_2).stream())
                                                                   .into(file));

        assertEquals("the directory after the refusal", Collections.emptyList(), this.namesInFolder());
    }

    @Test
    public void aRefusedStreamKeepsAnExistingTarget() throws Exception
    {
        File target = this.targetWithOldContent();

        assertThrows(IllegalArgumentException.class, () -> VCFUtils.write(mixedVersionRecords(VCFVersion.V4_2, VCFVersion.V4_3).stream())
                                                                   .into(target));

        assertEquals("the directory after the refusal", Collections.singletonList("target.vcf"), this.namesInFolder());
        assertArrayEquals("bytes of the target after the refusal", OLD_CONTENT.getBytes(StandardCharsets.UTF_8), Files.readAllBytes(target.toPath()));
        assertDeletable(target);
    }

    @Test
    public void aRecordWithoutAVersionFollowsTheHeaderOfAVersion43Record() throws Exception
    {
        List<VCFRecord> records = Arrays.asList(record("rs1", "X=a", VCFVersion.V4_3), record("rs2", "X=a%3Ab", null));

        String written = write(records);

        assertEquals("##fileformat=VCFv4.3", firstLineOf(written));
        VCFData readBack = read(written);
        assertEquals(VCFVersion.V4_3, readBack.getMetaInfo()
                                              .getVersion());
        List<VCFRecord> readRecords = recordsOf(readBack);
        assertEquals(2, readRecords.size());
        assertEquals("value of the record with a version", "a", readRecords.get(0)
                                                                           .parseInfo()
                                                                           .get("X"));
        assertEquals("value of the record without a version, which the version 4.3 file decodes", "a:b", readRecords.get(1)
                                                                                                                    .parseInfo()
                                                                                                                    .get("X"));
    }

    @Test
    public void aStreamOfRecordsWithoutAVersionIsWrittenAsVersion42() throws Exception
    {
        String written = write(Arrays.asList(record("rs1", "X=a%3Ab", null), record("rs2", "X=b", null)));

        assertEquals("##fileformat=VCFv4.2", firstLineOf(written));
        assertEquals("a%3Ab", recordsOf(read(written)).get(0)
                                                      .parseInfo()
                                                      .get("X"));
    }

    @Test
    public void aStreamThatStartsWithoutAVersionAndDeclaresVersion43LaterIsRefusedAndNamesTheDefault() throws Exception
    {
        IllegalArgumentException exception = assertThrows(IllegalArgumentException.class,
                                                          () -> write(Arrays.asList(record("rs1", "X=a", null), record("rs2", "X=b", VCFVersion.V4_3))));

        assertTrue(exception.getMessage(), exception.getMessage()
                                                    .contains("VCFv4.2"));
        assertTrue(exception.getMessage(), exception.getMessage()
                                                    .contains("VCFv4.3"));
        assertTrue("the message says that the first record declared none: " + exception.getMessage(), exception.getMessage()
                                                                                                               .contains("declared none"));
    }

    @Test
    public void aStreamThatStartsWithoutAVersionAndDeclaresVersion42LaterIsAccepted() throws Exception
    {
        String written = write(Arrays.asList(record("rs1", "X=a%3Ab", null), record("rs2", "X=b%3Ac", VCFVersion.V4_2)));

        assertEquals("##fileformat=VCFv4.2", firstLineOf(written));
        List<VCFRecord> readRecords = recordsOf(read(written));
        assertEquals(2, readRecords.size());
        assertEquals("a%3Ab", readRecords.get(0)
                                         .parseInfo()
                                         .get("X"));
        assertEquals("b%3Ac", readRecords.get(1)
                                         .parseInfo()
                                         .get("X"));
    }

    // ------------------------------------------------------------------ versions the library has no rules of its own for

    @Test
    public void aFileOfVersion40IsWrittenAsVersion41AndAFileOfVersion45AsVersion44() throws Exception
    {
        VCFData version40 = read(fileOf("VCFv4.0", "X=a%3Ab"));
        VCFData version45 = read(fileOf("VCFv4.5", "X=a%3Ab"));

        String written40 = write(recordsOf(version40));
        String written45 = write(recordsOf(version45));

        assertEquals("##fileformat=VCFv4.1", firstLineOf(written40));
        assertEquals("##fileformat=VCFv4.4", firstLineOf(written45));
        assertEquals("value read back from the file written from VCFv4.0", "a%3Ab", recordsOf(read(written40)).get(0)
                                                                                                              .parseInfo()
                                                                                                              .get("X"));
        assertEquals("value read back from the file written from VCFv4.5", "a:b", recordsOf(read(written45)).get(0)
                                                                                                            .parseInfo()
                                                                                                            .get("X"));
        assertEquals(VCFVersion.V4_1, read(written40).getMetaInfo()
                                                     .getVersion());
        assertEquals(VCFVersion.V4_4, read(written45).getMetaInfo()
                                                     .getVersion());
    }
}
