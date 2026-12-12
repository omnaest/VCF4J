package org.omnaest.genomics.vcf;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;
import static org.junit.Assert.fail;

import java.io.IOException;
import java.io.InputStream;
import java.net.URISyntaxException;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Collectors;
import java.util.stream.Stream;

import org.junit.Test;
import org.junit.runner.RunWith;
import org.junit.runners.Parameterized;
import org.junit.runners.Parameterized.Parameters;
import org.omnaest.genomics.vcf.domain.VCFData;
import org.omnaest.genomics.vcf.domain.VCFRecord;
import org.omnaest.genomics.vcf.domain.VCFVersion;

/**
 * Reads every reference file below <code>src/test/resources/reference</code> through {@link VCFUtils#read()} and checks what the file itself says.<br>
 * <br>
 * The files are public test files of others, see <code>reference/NOTICE.md</code> for their origin and licence. One case runs per file, named by its path,
 * and a file that is added to the folder is picked up without a change here. A folder without a single file fails the test.<br>
 * <br>
 * Rules, per file:
 * <ul>
 * <li>The file is parsed without an exception.</li>
 * <li>{@link VCFData.VCFMetaInfo#getVersion()} is the version of the folder the file lies in. The folder v4.5 gives {@link VCFVersion#V4_4}, which is the
 * documented fallback for a newer 4.x file.</li>
 * <li>The number of records is the number of lines of the file, which do not start with # and are not blank.</li>
 * <li>The keys of {@link VCFData.VCFMetaInfo#getInfoFields()} and {@link VCFData.VCFMetaInfo#getFormatFields()} are the IDs of the ##INFO and ##FORMAT lines
 * of the file, each ID once, in the order of its first line.</li>
 * </ul>
 * The expected values are computed here from the text of the file alone. The header and version parsing of the library is deliberately not used for that,
 * because a check must not read its expectation from the code it checks.<br>
 * <br>
 * Known failures are pinned in {@link #KNOWN_FAILURES}: such a file must still fail with the message given there, so that a later fix turns the case red
 * and forces the entry to be removed.
 */
@RunWith(Parameterized.class)
public class VCFReferenceFilesTest
{
    private static final String                  REFERENCE_ROOT    = "/reference";

    /** the version of the library, which reads a file of the version named by its folder */
    private static final Map<String, VCFVersion> FOLDER_TO_VERSION = new LinkedHashMap<>();
    static
    {
        FOLDER_TO_VERSION.put("v4.1", VCFVersion.V4_1);
        FOLDER_TO_VERSION.put("v4.2", VCFVersion.V4_2);
        FOLDER_TO_VERSION.put("v4.3", VCFVersion.V4_3);
        FOLDER_TO_VERSION.put("v4.4", VCFVersion.V4_4);
        FOLDER_TO_VERSION.put("v4.5", VCFVersion.V4_4);
    }

    /**
     * Files that declare another version than the folder they lie in, by path, with the folder name of the version they declare. This is a fact about the
     * file, not a failure of the library: all eight are copies of the same two upstream files, which say ##fileformat=VCFv4.1 although they are filed in the
     * folder of a later version. The library reads them with the rules of the version they declare. The check below pins the declared text, so a changed file
     * does not slip through.
     */
    private static final Map<String, String> DECLARES_OTHER_VERSION = new LinkedHashMap<>();
    static
    {
        for (String folder : new String[] {"v4.2", "v4.3", "v4.4", "v4.5"})
        {
            DECLARES_OTHER_VERSION.put("vcf-validator/" + folder + "/passed_ploidy_000.vcf", "v4.1");
            DECLARES_OTHER_VERSION.put("vcf-validator/" + folder + "/passed_ploidy_001.vcf", "v4.1");
        }
    }

    /**
     * Known failures, by the path of the file (relative to the reference folder, with /) and the first line of the failure message that is expected for it.
     * Every entry names the reason. An entry that no longer fails fails the test, remove it then. There is none at the moment: every file of the reference
     * folder is read as it says. The two single values that are known defects are pinned in {@link VCFReferenceValuesTest}.
     */
    private static final Map<String, String> KNOWN_FAILURES = new LinkedHashMap<>();

    private static final Pattern             ID_PATTERN     = Pattern.compile("^##(INFO|FORMAT)=<ID=([^,>]+)");

    private final String                     name;
    private final Path                       file;
    private final String                     folderVersion;

    public VCFReferenceFilesTest(String name, Path file)
    {
        this.name = name;
        this.file = file;
        this.folderVersion = name.split("/")[1];
    }

    @Parameters(name = "{0}")
    public static Collection<Object[]> files() throws URISyntaxException, IOException
    {
        URL root = VCFReferenceFilesTest.class.getResource(REFERENCE_ROOT);
        assertTrue("The reference folder is missing from the test resources", root != null);
        Path rootPath = Paths.get(root.toURI());

        List<Object[]> parameters;
        try (Stream<Path> paths = Files.walk(rootPath))
        {
            parameters = paths.filter(Files::isRegularFile)
                              .filter(path -> path.getFileName()
                                                  .toString()
                                                  .endsWith(".vcf"))
                              .sorted()
                              .map(path -> new Object[] {rootPath.relativize(path)
                                                                 .toString()
                                                                 .replace('\\', '/'),
                                      path})
                              .collect(Collectors.toList());
        }
        assertFalse("No reference file found below " + rootPath, parameters.isEmpty());
        return parameters;
    }

    @Test
    public void testFileIsRead() throws Exception
    {
        String expectedFailure = KNOWN_FAILURES.get(this.name);
        if (expectedFailure == null)
        {
            this.verify();
        }
        else
        {
            try
            {
                this.verify();
            }
            catch (AssertionError | RuntimeException e)
            {
                assertTrue("Known failure of " + this.name + " fails differently: " + e, String.valueOf(e.getMessage())
                                                                                               .startsWith(expectedFailure));
                return;
            }
            fail("Known failure of " + this.name + " does not fail anymore, remove it from KNOWN_FAILURES");
        }
    }

    private void verify() throws IOException
    {
        String declaredFolder = DECLARES_OTHER_VERSION.getOrDefault(this.name, this.folderVersion);
        VCFVersion expectedVersion = FOLDER_TO_VERSION.get(declaredFolder);
        assertTrue("No expected version for the folder " + declaredFolder, expectedVersion != null);

        List<String> lines = this.readLines();
        List<String> dataLines = lines.stream()
                                      .filter(line -> !line.startsWith("#"))
                                      .filter(line -> !line.trim()
                                                           .isEmpty())
                                      .collect(Collectors.toList());
        List<String> expectedInfoIds = this.idsOf(lines, "INFO");
        List<String> expectedFormatIds = this.idsOf(lines, "FORMAT");
        String declaredFileFormat = lines.stream()
                                         .filter(line -> line.startsWith("##fileformat="))
                                         .map(line -> line.substring("##fileformat=".length()))
                                         .findFirst()
                                         .orElse(null);
        assertEquals("##fileformat of " + this.name + " against its folder", "VCF" + declaredFolder, declaredFileFormat);

        VCFData vcfData;
        List<VCFRecord> records;
        try (InputStream inputStream = Files.newInputStream(this.file))
        {
            vcfData = VCFUtils.read()
                              .from(inputStream)
                              .parse();
            records = vcfData.getRecords()
                             .collect(Collectors.toList());
        }

        assertEquals("version of " + this.name, expectedVersion, vcfData.getMetaInfo()
                                                                        .getVersion());
        assertEquals("file format of " + this.name, declaredFileFormat, vcfData.getMetaInfo()
                                                                               .getFileFormat());
        assertEquals("number of records of " + this.name, dataLines.size(), records.size());
        assertEquals("INFO ids of " + this.name, expectedInfoIds, new ArrayList<>(vcfData.getMetaInfo()
                                                                                         .getInfoFields()
                                                                                         .keySet()));
        assertEquals("FORMAT ids of " + this.name, expectedFormatIds, new ArrayList<>(vcfData.getMetaInfo()
                                                                                             .getFormatFields()
                                                                                             .keySet()));
        assertEquals("columns of the records of " + this.name, sorted(dataLines), sorted(records.stream()
                                                                                                .map(VCFReferenceFilesTest::toLine)
                                                                                                .collect(Collectors.toList())));
    }

    /** the columns of a record as they stand in the file, so that no value is lost, moved or changed on the way */
    private static String toLine(VCFRecord record)
    {
        List<String> columns = new ArrayList<>(Arrays.asList(record.getChromosome(), record.getPosition(), record.getId(), record.getReference(),
                                                             record.getAlternativeAlleles(), record.getQuality(), record.getFilter(), record.getInfo()));
        if (record.getFormat() != null)
        {
            columns.add(record.getFormat());
        }
        columns.addAll(record.getSampleFields()
                             .values());
        return String.join("\t", columns);
    }

    /** the records come grouped by chromosome, so only the set of lines is comparable */
    private static List<String> sorted(List<String> lines)
    {
        List<String> result = new ArrayList<>(lines);
        Collections.sort(result);
        return result;
    }
    /** the lines of the file, split at \r\n, \n or \r, without any help of the library */
    private List<String> readLines() throws IOException
    {
        String content = new String(Files.readAllBytes(this.file), StandardCharsets.UTF_8);
        List<String> lines = new ArrayList<>();
        for (String line : content.split("\r\n|\n|\r", -1))
        {
            lines.add(line);
        }
        return lines;
    }

    /** the ids of the ##INFO or ##FORMAT lines, each once, in the order of the first occurrence */
    private List<String> idsOf(List<String> lines, String kind)
    {
        LinkedHashSet<String> ids = new LinkedHashSet<>();
        for (String line : lines)
        {
            if (line.startsWith("##" + kind + "="))
            {
                Matcher matcher = ID_PATTERN.matcher(line);
                assertTrue("The check cannot read the id of the line: " + line, matcher.find() && kind.equals(matcher.group(1)));
                ids.add(matcher.group(2));
            }
        }
        return new ArrayList<>(ids);
    }
}
