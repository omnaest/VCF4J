/*******************************************************************************
 * Copyright 2021 Danny Kunz
 * 
 * Licensed under the Apache License, Version 2.0 (the "License"); you may not
 * use this file except in compliance with the License.  You may obtain a copy
 * of the License at
 * 
 *   http://www.apache.org/licenses/LICENSE-2.0
 * 
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS, WITHOUT
 * WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.  See the
 * License for the specific language governing permissions and limitations under
 * the License.
 ******************************************************************************/
/*

	Copyright 2017 Danny Kunz

	Licensed under the Apache License, Version 2.0 (the "License");
	you may not use this file except in compliance with the License.
	You may obtain a copy of the License at

		http://www.apache.org/licenses/LICENSE-2.0

	Unless required by applicable law or agreed to in writing, software
	distributed under the License is distributed on an "AS IS" BASIS,
	WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
	See the License for the specific language governing permissions and
	limitations under the License.


*/
package org.omnaest.genomics.vcf;

import java.io.ByteArrayInputStream;
import java.io.File;
import java.io.FileInputStream;
import java.io.FileNotFoundException;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.OutputStreamWriter;
import java.io.Reader;
import java.io.StringReader;
import java.io.Writer;
import java.nio.charset.CharacterCodingException;
import java.nio.charset.Charset;
import java.nio.charset.CharsetEncoder;
import java.nio.charset.CodingErrorAction;
import java.nio.charset.StandardCharsets;
import java.nio.file.AtomicMoveNotSupportedException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Iterator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.Set;
import java.util.UUID;
import java.util.regex.Pattern;
import java.util.stream.Collectors;
import java.util.stream.Stream;

import org.apache.commons.io.FileUtils;
import org.apache.commons.io.IOUtils;
import org.apache.commons.lang3.StringUtils;
import org.omnaest.genomics.vcf.components.GenomeApplicatorImpl;
import org.omnaest.genomics.vcf.components.VCFParserManager;
import org.omnaest.genomics.vcf.components.header.VCFFieldDefinitionParser;
import org.omnaest.genomics.vcf.components.parser.VCFParser;
import org.omnaest.genomics.vcf.components.parser.VCFParser_4_1;
import org.omnaest.genomics.vcf.components.parser.VCFParser_4_2;
import org.omnaest.genomics.vcf.components.parser.VCFParser_4_3;
import org.omnaest.genomics.vcf.components.parser.VCFParser_4_4;
import org.omnaest.genomics.vcf.domain.VCFData;
import org.omnaest.genomics.vcf.domain.VCFFieldDefinition;
import org.omnaest.genomics.vcf.domain.VCFRecord;
import org.omnaest.genomics.vcf.domain.VCFVersion;
import org.omnaest.utils.ListUtils;
import org.omnaest.utils.MatcherUtils;
import org.omnaest.utils.MatcherUtils.Match;
import org.omnaest.utils.PatternUtils;
import org.omnaest.utils.StreamUtils;
import org.omnaest.utils.element.bi.BiElement;
import org.omnaest.utils.zip.ZipUtils;

/**
 * Utils regarding the variant call format<br>
 * <br>
 * Example use:<br>
 * 
 * <pre>
 * VCFData vcfData = VCFUtils.read()
 *                           .from(new File("genome.vcf"))
 *                           .parse();
 * </pre>
 * 
 * @author omnaest
 */
public class VCFUtils
{
    private static VCFParserManager parserManager = new VCFParserManager().register(new VCFParser_4_1())
                                                                          .register(new VCFParser_4_2())
                                                                          .register(new VCFParser_4_3())
                                                                          .register(new VCFParser_4_4());

    public static interface VCFReader
    {
        /**
         * Similar to {@link #from(File, Charset)} with {@link StandardCharsets#UTF_8}
         * 
         * @param file
         * @return
         * @throws FileNotFoundException
         */
        public VCFReader from(File file) throws FileNotFoundException;

        /**
         * Similar to {@link #from(File)} but takes a file name as argument.
         * 
         * @param fileName
         * @return
         * @throws FileNotFoundException
         */
        public VCFReader fromFile(String fileName) throws FileNotFoundException;

        /**
         * Reads the {@link VCFRecord}s from a {@link File} with the given {@link Charset}
         * 
         * @param file
         * @param charset
         * @return
         * @throws FileNotFoundException
         */
        public VCFReader from(File file, Charset charset) throws FileNotFoundException;

        /**
         * Similar to {@link #from(File)} but assumes the file is in gzip (.gz) format
         * 
         * @param file
         * @return
         * @throws FileNotFoundException
         */
        public VCFReader fromGZip(File file) throws FileNotFoundException;

        /**
         * Reads the {@link VCFRecord}s from an {@link InputStream} using the given {@link Charset}
         * 
         * @param inputStream
         * @param charset
         * @return
         */
        public VCFReader from(InputStream inputStream, Charset charset);

        /**
         * Similar to {@link #from(InputStream, Charset)} with {@link StandardCharsets#UTF_8}
         * 
         * @param inputStream
         * @return
         */
        public VCFReader from(InputStream inputStream);

        /**
         * Similar to {@link #from(InputStream)}
         * 
         * @param data
         * @return
         */
        public VCFReader from(byte[] data);

        /**
         * Reads the {@link VCFRecord}s from a given {@link Reader}
         * 
         * @param reader
         * @return
         */
        public VCFReader from(Reader reader);

        /**
         * Reads the {@link VCFRecord}s from a given {@link String}
         * 
         * @param vcfContent
         * @return
         */
        public VCFReader from(String vcfContent);

        /**
         * Parses the {@link VCFRecord}s and closes the underlying parser. This operation is not repeatable. This operation does not load the content into
         * memory and is implemented for large vcf file {@link Stream} processing.
         * 
         * @return
         */
        public Stream<VCFRecord> parseOnce();

        /**
         * Parses the {@link VCFRecord}s and constructs an in memory {@link VCFData} instance with the complete content.<br>
         * <br>
         * {@link VCFData#getRecords()} returns the records in the order of the data lines of the file, also if the records of a chromosome are not contiguous.
         * The {@link VCFData#applicator()} groups the same records by chromosome, in the order of the first record of each chromosome.
         *
         * @return
         */
        public VCFData parse();

    }

    public static VCFReader read()
    {
        return new VCFReader() {
            private Reader reader;

            @Override
            public VCFReader from(File file) throws FileNotFoundException
            {
                return this.from(file, StandardCharsets.UTF_8);
            }

            @Override
            public VCFReader fromFile(String fileName) throws FileNotFoundException
            {
                return this.from(new File(fileName));
            }

            @Override
            public VCFReader from(File file, Charset charset) throws FileNotFoundException
            {
                return this.from(new FileInputStream(file), charset);
            }

            @Override
            public VCFReader from(InputStream inputStream, Charset charset)
            {
                return this.from(new InputStreamReader(inputStream, charset));
            }

            @Override
            public VCFReader from(InputStream inputStream)
            {
                return this.from(inputStream, StandardCharsets.UTF_8);
            }

            @Override
            public VCFReader from(byte[] data)
            {
                return this.from(new ByteArrayInputStream(data));
            }

            @Override
            public VCFReader from(Reader reader)
            {
                this.reader = IOUtils.toBufferedReader(reader, 32 * 1024 * 1024);
                return this;
            }

            @Override
            public VCFReader from(String vcfContent)
            {
                return this.from(new StringReader(vcfContent));
            }

            @Override
            public VCFData parse()
            {
                BiElement<Stream<VCFRecord>, Map<String, List<String>>> recordsWithComments = this.parseOnceWithComments();

                // the records in the order of the data lines of the file, which is what getRecords() returns
                List<VCFRecord> records = Collections.unmodifiableList(recordsWithComments.getFirst()
                                                                                          .collect(Collectors.toList()));

                // the same records grouped by chromosome, by the key that the lookups by chromosome name use too: chromosomes in the order of their first record,
                // the records of each in the order of the file
                Map<String, List<VCFRecord>> chromosomeToRecords = records.stream()
                                                                          .collect(Collectors.groupingBy(record -> GenomeApplicatorImpl.normalizeChromosome(record.getChromosome()),
                                                                                                         LinkedHashMap::new, Collectors.toList()));
                Map<String, List<String>> comments = recordsWithComments.getSecond();

                // the header definitions are parsed once, no matter how often they are read
                Map<String, VCFFieldDefinition> infoFields = VCFFieldDefinitionParser.parse(comments.get("INFO"));
                Map<String, VCFFieldDefinition> formatFields = VCFFieldDefinitionParser.parse(comments.get("FORMAT"));

                return new VCFData() {
                    @Override
                    public Stream<VCFRecord> getRecords()
                    {
                        return records.stream();
                    }

                    @Override
                    public GenomeApplicator applicator()
                    {
                        return new GenomeApplicatorImpl(chromosomeToRecords);
                    }

                    @Override
                    public VCFMetaInfo getMetaInfo()
                    {
                        return new VCFMetaInfo() {
                            @Override
                            public String getReference()
                            {
                                return ListUtils.first(comments.get("reference"));
                            }

                            @Override
                            public String getParsedHumanReferenceGenome()
                            {
                                String reference = this.getReference();
                                Optional<Stream<Match>> matches = PatternUtils.matcher()
                                                                              .of(Pattern.compile("hg[0-9]+|GRCH[0-9]+", Pattern.CASE_INSENSITIVE))
                                                                              .findIn(reference);
                                if (!matches.isPresent())
                                {
                                    return null;
                                }
                                else
                                {
                                    return matches.get()
                                                  .findFirst()
                                                  .get()
                                                  .getMatchRegion();
                                }
                            }

                            @Override
                            public String getFileFormat()
                            {
                                return ListUtils.first(comments.get("fileformat"));
                            }

                            @Override
                            public Map<String, VCFFieldDefinition> getInfoFields()
                            {
                                return infoFields;
                            }

                            @Override
                            public Map<String, VCFFieldDefinition> getFormatFields()
                            {
                                return formatFields;
                            }

                            @Override
                            public String getFileDate()
                            {
                                return ListUtils.first(comments.get("fileDate"));
                            }

                            @Override
                            public SampleInfos getSampleInfos()
                            {
                                Map<String, Map<String, String>> retmap = new LinkedHashMap<>();

                                String sampleStr = ListUtils.first(comments.get("SAMPLE"));

                                MatcherUtils.matcher()
                                            .of(Pattern.compile("\\<([^\\>]*)\\>"))
                                            .findIn(sampleStr)
                                            .ifPresent(matches ->
                                            {
                                                matches.forEach(match ->
                                                {
                                                    String singleSampleStr = match.getSubGroupsAsStream()
                                                                                  .findFirst()
                                                                                  .orElse(null);
                                                    Map<String, String> sampleMap = new LinkedHashMap<>();
                                                    org.omnaest.utils.StringUtils.splitToStream(singleSampleStr, ",")
                                                                                 .forEach(keyAndValue ->
                                                                                 {
                                                                                     MatcherUtils.matcher()
                                                                                                 .of(Pattern.compile("([^\\=]+)\\=(.*)"))
                                                                                                 .matchAgainst(keyAndValue)
                                                                                                 .map(keyAndValueMatch -> keyAndValueMatch.getGroups())
                                                                                                 .ifPresent(keyAndValueMatchGroups ->
                                                                                                 {
                                                                                                     String key = keyAndValueMatchGroups.get(1);
                                                                                                     String value = keyAndValueMatchGroups.get(2);

                                                                                                     sampleMap.put(key, value);
                                                                                                 });
                                                                                 });

                                                    String id = sampleMap.get("ID");
                                                    retmap.put(id, sampleMap);
                                                });
                                            });

                                return new SampleInfos() {
                                    @Override
                                    public Map<String, String> getSampleInfo(String id)
                                    {
                                        return retmap.get(id);
                                    }

                                    @Override
                                    public Set<String> getIds()
                                    {
                                        return retmap.keySet();
                                    }
                                };
                            }
                        };
                    }

                };
            }

            @Override
            public Stream<VCFRecord> parseOnce()
            {
                return this.parseOnceWithComments()
                           .getFirst();

            }

            public BiElement<Stream<VCFRecord>, Map<String, List<String>>> parseOnceWithComments()
            {
                Stream<String> lines = StreamUtils.fromReaderAsLines(this.reader)
                                                  .filter(line -> !StringUtils.isBlank(line));

                VCFParser parser = parserManager.getInstance(lines);

                return BiElement.of(parser.getRecords(), parser.getComments());

            }

            @Override
            public VCFReader fromGZip(File file) throws FileNotFoundException
            {
                try
                {
                    return this.from(ZipUtils.read()
                                             .fromGzip(file)
                                             .asInputStream());
                }
                catch (FileNotFoundException e)
                {
                    throw e;
                }
                catch (IOException e)
                {
                    throw new IllegalStateException(e);
                }
            }

        };
    }

    public static VCFParserManager getParserManager()
    {
        return parserManager;
    }

    /**
     * The target of {@link VCFUtils#write(Stream)}. Every <code>into</code> method consumes the stream of the writer, so a writer writes once.
     */
    public static interface VCFWriter
    {

        /**
         * Writes the records into the given {@link Writer} and closes it, after a successful write and after a failed one, whether the failure is an
         * {@link IOException} or an {@link IllegalArgumentException} because the records declare different versions (see {@link VCFUtils#write(Stream)}).
         * After a failure the writer holds what was written before it, the header and the records before the failing one, and is closed.
         *
         * @param writer
         * @throws IOException
         * @throws IllegalArgumentException
         *             if a record declares another version than the header names
         */
        void into(Writer writer) throws IOException;

        /**
         * Similar to {@link #into(File, Charset)} with {@link StandardCharsets#UTF_8}
         *
         * @param file
         * @throws IOException
         */
        void into(File file) throws IOException;

        /**
         * Similar to {@link #into(File)} but takes a file name as argument.
         *
         * @param fileName
         * @throws IOException
         */
        void intoFile(String fileName) throws IOException;

        /**
         * Writes the records into the given file, encoded with the given {@link Charset}, which replaces an existing file. Missing parent directories are
         * created first and stay, whatever happens afterwards.<br>
         * <br>
         * The records are written into a temporary file in the directory of the file, which is closed and then moved onto the file, atomically where the file
         * system allows it. Its name starts with <code>vcf4j-</code> and ends with <code>.tmp</code>. So the file is never seen half written, and if the
         * write fails for any reason, an {@link IOException}, an {@link IllegalArgumentException} for records of different versions or any other exception,
         * the temporary file is deleted and the file is as it was before: an existing file keeps its content, and a missing file is still missing. The
         * temporary file is closed before it is deleted, so no failure leaves a file that is held open.<br>
         * <br>
         * A character that the {@link Charset} cannot encode fails the write with a {@link CharacterCodingException}, which is an {@link IOException}, and is
         * never replaced by a substitute character.<br>
         * <br>
         * Because the file is replaced and not overwritten, an existing file that another process holds open cannot be replaced on every platform, and the
         * write fails then, and the attributes of an existing file (owner, permissions, access control list) and links to it are not kept: the new file is a
         * new file with the default attributes of the directory, and a symbolic link as the file is replaced by the new file. The directory must be
         * writable.
         *
         * @param file
         * @param encoding
         * @throws IOException
         * @throws IllegalArgumentException
         *             if a record declares another version than the header names
         */
        void into(File file, Charset encoding) throws IOException;

    }

    /**
     * The {@link VCFVersion} a file is written under if its first record declares none ({@link VCFRecord#getVersion()} is null) and for a stream without a
     * record. It is VCF 4.2, the newest version whose values are not percent encoded: the values of a record built without a version are the text it was built
     * with, and under this version they are read back as they were built.
     */
    private static final VCFVersion DEFAULT_WRITE_VERSION = VCFVersion.V4_2;

    /** the name of the temporary file {@link VCFWriter#into(File, Charset)} writes into before it moves the file to its place, which is no VCF file name */
    private static final String     TEMPORARY_FILE_PREFIX = "vcf4j-";
    private static final String     TEMPORARY_FILE_SUFFIX = ".tmp";

    /**
     * Returns a {@link VCFWriter} that writes the given records as a VCF file of the version the records declare, see {@link VCFRecord#getVersion()}: the
     * version they were read with, or built with.
     * <ul>
     * <li>The first line of the file is <code>##fileformat=</code> with the file format of the version of the first record, for example
     * <code>VCFv4.2</code>.</li>
     * <li>A record that declares no version (it was built without one) follows the version of the header and is written as it is. If the first record declares
     * none, or if there is no record at all, the file is written as VCF 4.2, which is the version under which the values of such a record are read back as
     * they were built, because VCF 4.2 has no percent encoding. Under a version since VCF 4.3 the text of a record without a version that holds a percent
     * sequence like <code>a%3Ab</code> is read back decoded, so build such records with their version.</li>
     * <li>The values are written as the text the records hold: for a record of VCF 4.3 or later that text is percent encoded already, for older versions it
     * is not. So reading the file back gives the same version and the same values.</li>
     * <li>A record that declares another version than the header names is refused with an {@link IllegalArgumentException}, whose message names both versions
     * and, if the version of the header is the default because the first record declared none, says so. The records are not collected before the header is
     * written, so a stream that starts with records without a version and declares a version other than VCF 4.2 later is refused too. The refusal is thrown by
     * the <code>into</code> method when it reaches the record. {@link VCFWriter#into(Writer)} then holds the header and the records before it, and closes the
     * writer; {@link VCFWriter#into(File, Charset)} leaves no file.</li>
     * <li>The versions are VCF 4.1 to 4.4, those of {@link VCFVersion}. A record read from a file that declares VCFv4.0 holds VCF 4.1, the version whose rules
     * it was read with, and a file of VCFv4.5 holds VCF 4.4, so such a file is written as VCFv4.1 and VCFv4.4. The declared text is not kept by the
     * record.</li>
     * </ul>
     * <b>What differs from the writer before this version</b>, which wrote every file as VCFv4.3 with the values of the records as they were:
     * <ol>
     * <li>Records read from a file of VCF 4.1, 4.2 or 4.4 are written under their own version, and no longer as VCFv4.3.</li>
     * <li>Records without a version, and an empty stream, are written as VCFv4.2, and no longer as VCFv4.3.</li>
     * <li>Records read from a file of VCFv4.0 or VCFv4.5 are written as VCFv4.1 or VCFv4.4, see above.</li>
     * <li>{@link VCFWriter#into(File, Charset)} works with every {@link Charset}. It failed for every charset other than UTF-8 with an
     * {@link IllegalStateException} of the library it used. A character the charset cannot encode fails the write with a {@link CharacterCodingException}.</li>
     * <li>{@link VCFRecord#getVersion()} is new.</li>
     * <li>A write into a file goes through a temporary file, see {@link VCFWriter#into(File, Charset)}: an existing file is kept if the write fails, an
     * existing file that another process holds open makes the write fail where it was overwritten before, and attributes of or links to an existing file are
     * not kept.</li>
     * <li>Records of different versions in one stream are refused, where they were written under one version with unchanged values.</li>
     * </ol>
     *
     * @param vcfData
     *            the records, which are consumed by the one <code>into</code> call
     * @return
     */
    public static VCFWriter write(Stream<VCFRecord> vcfData)
    {
        return new VCFWriter() {
            @Override
            public void into(Writer writer) throws IOException
            {
                try (writer)
                {
                    Iterator<VCFRecord> records = vcfData.iterator();
                    VCFRecord first = records.hasNext() ? records.next() : null;
                    VCFVersion declaredVersion = first != null ? first.getVersion() : null;
                    VCFVersion version = declaredVersion != null ? declaredVersion : DEFAULT_WRITE_VERSION;

                    writer.write("##fileformat=" + version.getFileFormat() + "\n");
                    writer.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t000000001\n");

                    if (first != null)
                    {
                        writeRecord(writer, first);
                    }
                    while (records.hasNext())
                    {
                        VCFRecord record = records.next();
                        requireVersion(record, version, declaredVersion == null);
                        writeRecord(writer, record);
                    }

                    writer.flush();
                }
            }

            @Override
            public void into(File file, Charset encoding) throws IOException
            {
                FileUtils.forceMkdirParent(file);
                Path target = file.getAbsoluteFile()
                                  .toPath();
                Path temporary = target.resolveSibling(TEMPORARY_FILE_PREFIX + UUID.randomUUID() + TEMPORARY_FILE_SUFFIX);
                try
                {
                    CharsetEncoder encoder = encoding.newEncoder()
                                                     .onMalformedInput(CodingErrorAction.REPORT)
                                                     .onUnmappableCharacter(CodingErrorAction.REPORT);
                    this.into(new OutputStreamWriter(Files.newOutputStream(temporary, StandardOpenOption.CREATE_NEW), encoder));
                    replace(target, temporary);
                }
                catch (IOException | RuntimeException | Error e)
                {
                    discard(temporary, e);
                    throw e;
                }
            }

            @Override
            public void into(File file) throws IOException
            {
                this.into(file, StandardCharsets.UTF_8);
            }

            @Override
            public void intoFile(String fileName) throws IOException
            {
                this.into(new File(fileName));
            }
        };
    }

    private static void writeRecord(Writer writer, VCFRecord record) throws IOException
    {
        List<String> list = new ArrayList<>();

        list.add(record.getChromosome());
        list.add(record.getPosition());
        list.add(record.getId());
        list.add(record.getReference());
        list.add(record.getAlternativeAlleles());
        list.add(record.getQuality());
        list.add(record.getFilter());
        list.add(record.getInfo());
        list.add(record.getFormat());
        list.addAll(record.getSampleFields()
                          .values());

        writer.write(list.stream()
                         .collect(Collectors.joining("\t")));
        writer.write("\n");
    }

    /**
     * Refuses a record that declares another version than the header names. A record that declares none follows the header.
     */
    private static void requireVersion(VCFRecord record, VCFVersion headerVersion, boolean headerVersionIsDefault)
    {
        VCFVersion declaredVersion = record.getVersion();
        if (declaredVersion != null && declaredVersion != headerVersion)
        {
            String origin = headerVersionIsDefault ? "the first record declared none, so the header names the default " : "the first record declares ";
            throw new IllegalArgumentException("The records of one file must declare one version: " + origin + headerVersion.getFileFormat()
                                               + ", but a later record declares " + declaredVersion.getFileFormat());
        }
    }

    /**
     * Moves the source onto the target, which an existing target does not hinder. It is atomic where the file system supports it.
     */
    private static void replace(Path target, Path source) throws IOException
    {
        try
        {
            Files.move(source, target, StandardCopyOption.ATOMIC_MOVE);
        }
        catch (AtomicMoveNotSupportedException e)
        {
            Files.move(source, target, StandardCopyOption.REPLACE_EXISTING);
        }
    }

    /**
     * Deletes the temporary file after the given failure and keeps a failure of the delete from replacing it
     */
    private static void discard(Path temporary, Throwable failure)
    {
        try
        {
            Files.deleteIfExists(temporary);
        }
        catch (IOException e)
        {
            failure.addSuppressed(e);
        }
    }

}
