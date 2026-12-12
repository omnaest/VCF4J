package org.omnaest.genomics.vcf.components.parser;

import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Optional;
import java.util.concurrent.ConcurrentHashMap;
import java.util.function.Predicate;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Stream;

import org.apache.commons.lang3.StringUtils;
import org.apache.commons.lang3.Strings;
import org.omnaest.genomics.vcf.domain.VCFRecord;
import org.omnaest.genomics.vcf.domain.VCFVersion;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

/**
 * The parsing logic the versioned parser factories {@link VCFParser_4_1} to {@link VCFParser_4_4} share. Each of them only names its {@link VCFVersion}.<br>
 * <br>
 * A factory handles a file if {@link VCFVersion#resolve(String)} maps the ##fileformat value of the file to its version. Since that mapping gives one version
 * for any VCF 4.x, exactly one of these factories handles any such file: the newest factory handles the newer, unknown 4.x versions and the oldest one the
 * older ones.
 */
abstract class AbstractVersionedVCFParserFactory implements VCFParserFactory
{
    private static final Logger  LOG                      = LoggerFactory.getLogger(AbstractVersionedVCFParserFactory.class);

    /** the ##fileformat line, with the version text as group */
    private static final Pattern FILE_FORMAT_LINE_PATTERN = Pattern.compile("^#+fileformat=(.*)$", Pattern.CASE_INSENSITIVE);

    /**
     * Collects the ##key=value lines of a file and lets the other lines pass.<br>
     * <br>
     * The key of a line is one or more letters, digits, underscores, dots or hyphens, like <code>fileDate</code>, <code>bcftools_viewVersion</code> or
     * <code>x.y-z</code>, and the value is everything after the first equals sign, so <code>##key=a=b</code> gives the key <code>key</code> and the value
     * <code>a=b</code>. The specifications of VCF 4.1 to 4.5 say only that a meta-information line is a <code>##key=value</code> pair and name no character
     * set for the key (the character sets that VCF 4.3 and later give are for the INFO and FORMAT keys of the data lines, not for the keys of the header
     * lines), so this one is chosen to take the keys real files use. A line of another shape, like <code>##=value</code>, <code>##my key=value</code> or
     * <code>#key=value</code>, is dropped from the comments.
     */
    static class CommentFilter implements Predicate<String>
    {
        /** a ##key=value line, with the key as first group and the value as second group; the key has no equals sign, so the first one splits the line */
        private static final Pattern      META_INFORMATION_LINE_PATTERN = Pattern.compile("##([a-zA-Z0-9_.\\-]+)=(.*)");

        private Map<String, List<String>> commentMap                    = new ConcurrentHashMap<>();

        @Override
        public boolean test(String line)
        {
            boolean isCommentLine = Strings.CS.startsWith(line, "#");
            if (isCommentLine)
            {
                Matcher matcher = META_INFORMATION_LINE_PATTERN.matcher(line);
                if (matcher.matches())
                {
                    this.commentMap.computeIfAbsent(matcher.group(1), k -> new ArrayList<>())
                                   .add(matcher.group(2));
                }
            }
            return !isCommentLine;
        }

        public Map<String, List<String>> getCommentMap()
        {
            return this.commentMap;
        }

    }

    private final VCFVersion version;

    protected AbstractVersionedVCFParserFactory(VCFVersion version)
    {
        super();
        this.version = Objects.requireNonNull(version);
    }

    @Override
    public double getVersion()
    {
        return Double.parseDouble(this.version.getMajor() + "." + this.version.getMinor());
    }

    @Override
    public VCFParserFactoryWithHeader withHeaders(List<String> headers)
    {
        boolean handled = this.determineFileFormat(headers)
                              .flatMap(VCFVersion::resolve)
                              .filter(this.version::equals)
                              .isPresent();
        Map<Integer, String> columnIndexToField = this.determineColumns(headers);
        return new VCFParserFactoryWithHeader() {
            @Override
            public boolean canHandle()
            {
                return handled;
            }

            @Override
            public VCFParser createInstance(Stream<String> lines)
            {
                return new VCFParser() {
                    private CommentFilter commentFilter = new CommentFilter();

                    @Override
                    public Stream<VCFRecord> getRecords()
                    {
                        return lines.filter(this.commentFilter)
                                    .map(this::mapToRecord);
                    }

                    @Override
                    public Map<String, List<String>> getComments()
                    {
                        return this.commentFilter.getCommentMap();
                    }

                    private VCFRecord mapToRecord(String line)
                    {
                        Map<String, String> retmap = new LinkedHashMap<>();
                        String[] tokens = StringUtils.splitPreserveAllTokens(line, "\t");
                        for (int ii = 0; ii < tokens.length; ii++)
                        {
                            String field = columnIndexToField.get(ii);
                            String value = tokens[ii];
                            if (StringUtils.isBlank(field))
                            {
                                LOG.warn("Unmapped field value: " + value + "(" + line + ")");
                            }
                            else
                            {
                                retmap.put(field, value);
                            }
                        }

                        //
                        String chromosome = retmap.remove("CHROM");
                        String position = retmap.remove("POS");
                        String id = retmap.remove("ID");
                        String reference = retmap.remove("REF");
                        String alternativeAlleles = retmap.remove("ALT");
                        String quality = retmap.remove("QUAL");
                        String filter = retmap.remove("FILTER");
                        String info = retmap.remove("INFO");
                        String format = retmap.remove("FORMAT");
                        Map<String, String> sampleFields = retmap;
                        return new VCFRecord(chromosome, position, id, reference, alternativeAlleles, quality, filter, info, format, sampleFields,
                                             AbstractVersionedVCFParserFactory.this.version);
                    }
                };
            }
        };
    }

    private Map<Integer, String> determineColumns(List<String> headers)
    {
        Map<Integer, String> retmap = new LinkedHashMap<>();

        String columnLine = headers.stream()
                                   .filter(line -> Strings.CS.startsWith(line, "#") && !Strings.CS.startsWith(line, "##"))
                                   .findFirst()
                                   .orElse(null);
        if (columnLine == null)
        {
            columnLine = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
        }

        String[] tokens = StringUtils.splitPreserveAllTokens(Strings.CS.removeStart(columnLine, "#")
                                                                       .trim(),
                                                             "\t");
        for (int ii = 0; ii < tokens.length; ii++)
        {
            retmap.put(ii, tokens[ii]);
        }

        return retmap;
    }

    /** the value of the first ##fileformat line, e.g. "VCFv4.2" */
    private Optional<String> determineFileFormat(List<String> headers)
    {
        return headers.stream()
                      .map(FILE_FORMAT_LINE_PATTERN::matcher)
                      .filter(Matcher::matches)
                      .map(matcher -> matcher.group(1))
                      .findFirst();
    }

}
