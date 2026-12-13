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
package org.omnaest.genomics.vcf.domain;

import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.Set;
import java.util.function.Function;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Collector;
import java.util.stream.Collectors;
import java.util.stream.Stream;

import org.apache.commons.lang3.StringUtils;
import org.apache.commons.lang3.Strings;
import org.apache.commons.lang3.math.NumberUtils;
import org.omnaest.utils.CollectorUtils;
import org.omnaest.utils.ListUtils;
import org.omnaest.utils.MapUtils;
import org.omnaest.utils.StreamUtils;

/**
 * Representation of a single record within a VCF file.<br>
 * <br>
 * For a record of a version with percent encoded values (since VCF 4.3, see {@link VCFVersion#isPercentEncoded()}) these reads return decoded values:
 * {@link #parseInfo()} and the reads built on it ({@link #getInfo(AdditionalInfo)}, {@link #getInfoValue(AdditionalInfo)}, {@link #getInfoTokens(AdditionalInfo)}
 * and its kin), and {@link #parseSampleFields()}. The raw reads {@link #getInfo()} and {@link #getSampleFields()} return the text of the file.
 *
 * @see #parseInfo()
 * @see #parseSampleFields()
 * @author omnaest
 */
public class VCFRecord
{
    public static final String   SEMICOLON            = ";";
    public static final String   DOT                  = ".";

    /** the percent encoded characters defined since VCF 4.3, which are decoded in a single pass */
    private static final Pattern PERCENT_CODE_PATTERN = Pattern.compile("%(3A|3B|3D|25|2C|0D|0A|09)", Pattern.CASE_INSENSITIVE);

    private String               chromosome;
    private String               position;
    private String               id;
    private String               reference;
    private String               alternativeAlleles;
    private String               quality;
    private String               filter;
    private String               info;
    private String               format;
    private Map<String, String>  sampleFields;
    private VCFVersion           version;

    public VCFRecord(String chromosome, String position, String id, String reference, String alternativeAlleles, String quality, String filter, String info, String format, Map<String, String> sampleFields)
    {
        super();
        this.chromosome = chromosome;
        this.position = position;
        this.id = id;
        this.reference = reference;
        this.alternativeAlleles = alternativeAlleles;
        this.quality = quality;
        this.filter = filter;
        this.info = info;
        this.format = format;
        this.sampleFields = sampleFields;
    }

    /**
     * @param version
     *            the {@link VCFVersion} whose rules the record was read with, which is null for none. If its values are percent encoded
     *            ({@link VCFVersion#isPercentEncoded()}, as since VCF 4.3), the record decodes them in {@link #parseInfo()} and the reads built on it, and in
     *            {@link #parseSampleFields()}. The raw reads {@link #getInfo()} and {@link #getSampleFields()} never decode. Without a version, as with the
     *            constructor above, nothing is decoded.
     */
    public VCFRecord(String chromosome, String position, String id, String reference, String alternativeAlleles, String quality, String filter, String info, String format, Map<String, String> sampleFields, VCFVersion version)
    {
        this(chromosome, position, id, reference, alternativeAlleles, quality, filter, info, format, sampleFields);
        this.version = version;
    }

    /**
     * Returns the {@link VCFVersion} the record was read with, which is the version whose rules the parser applied to its file, or built with, which is the
     * version given to the constructor. It is null for a record built without one.<br>
     * <br>
     * The writer, <code>VCFUtils.write(Stream)</code>, writes the file of the records under this version.
     *
     * @return the version of the record, or null for none
     */
    public VCFVersion getVersion()
    {
        return this.version;
    }

    public String getChromosome()
    {
        return this.chromosome;
    }

    /**
     * Returns the POS column
     * 
     * @return
     */
    public String getPosition()
    {
        return this.position;
    }

    /**
     * Returns the ID column
     * 
     * @return
     */
    public String getId()
    {
        return this.id;
    }

    /**
     * Returns a instance of a {@link Set} which returns all by {@value #SEMICOLON} separated values of the {@link #getId()} field. This ignores also
     * {@value #DOT} values.
     * 
     * @return
     */
    public Set<String> getIds()
    {
        return Optional.ofNullable(this.id)
                       .map(id -> StringUtils.splitByWholeSeparator(id, SEMICOLON))
                       .map(Arrays::asList)
                       .map(List::stream)
                       .orElse(Stream.empty())
                       .map(StringUtils::trim)
                       .filter(StringUtils::isNotBlank)
                       .filter(id -> !Strings.CS.equals(DOT, id))
                       .collect(Collectors.toSet());
    }

    /**
     * Returns the REF column
     * 
     * @return
     */
    public String getReference()
    {
        return this.reference;
    }

    /**
     * Returns the ALT column
     * 
     * @return
     */
    public String getAlternativeAlleles()
    {
        return this.alternativeAlleles;
    }

    /**
     * Returns the alternative alleles of the ALT column one by one, in their order. The missing value {@value #DOT} gives an empty list.
     * 
     * @return
     */
    public List<String> getAlternativeAlleleList()
    {
        return Optional.ofNullable(this.alternativeAlleles)
                       .map(alleles -> StringUtils.split(alleles, ','))
                       .map(Arrays::stream)
                       .orElse(Stream.empty())
                       .map(String::trim)
                       .filter(StringUtils::isNotBlank)
                       .filter(allele -> !DOT.equals(allele))
                       .collect(Collectors.toList());
    }

    /**
     * Returns true, if at least one alternative allele of {@link #getAlternativeAlleleList()} is a symbolic allele, which is a whole allele in angle brackets
     * like <code>&lt;DEL&gt;</code>, <code>&lt;DUP:TANDEM&gt;</code>, <code>&lt;DEL:ME:SOME1&gt;</code> or <code>&lt;*&gt;</code>.<br>
     * <br>
     * It is false for an allele that is none of these, in particular for
     * <ul>
     * <li>a breakend like <code>T[chrA:5[</code>, <code>]chrA:2]A</code> or <code>]1:100]AGT</code>,</li>
     * <li>a single breakend like <code>.A</code>, <code>A.</code> or <code>.CCCCCCG</code>,</li>
     * <li>the spanning deletion <code>*</code>,</li>
     * <li>an allele of plain bases like <code>T</code> or <code>CT</code>.</li>
     * </ul>
     *
     * @return
     */
    public boolean hasSymbolicAlternativeAllele()
    {
        return this.getAlternativeAlleleList()
                   .stream()
                   .anyMatch(allele -> allele.startsWith("<") && allele.endsWith(">"));
    }

    /**
     * Returns the QUAL column
     * 
     * @return
     */
    public String getQuality()
    {
        return this.quality;
    }

    /**
     * Returns the FILTER column
     * 
     * @return
     */
    public String getFilter()
    {
        return this.filter;
    }

    /**
     * Returns the INFO column as the raw text of the file. It is never percent decoded, and it is the missing value {@value #DOT} as it stands there, see
     * {@link #parseInfo()} for the decoded values, which are none for the missing value.
     *
     * @see #getInfo(AdditionalInfo)
     * @see #parseInfo()
     * @return
     */
    public String getInfo()
    {
        return this.info;
    }

    /**
     * Returns the format {@link String} like e.g. GT:GQ:AB:DP:FC:INS:DEL:AD:QS
     * 
     * @return
     */
    public String getFormat()
    {
        return this.format;
    }

    /**
     * Returns the additional sample columns and their {@link String} value as the raw text of the file. It is never percent decoded. Please consider using
     * {@link #parseSampleFields()}, which splits the values by the {@link #getFormat()} and decodes them for a record of VCF 4.3 or later.
     * 
     * @see #parseSampleFields()
     * @return
     */
    public Map<String, String> getSampleFields()
    {
        return this.sampleFields;
    }

    public static interface SampleFields
    {
        public static class NonUniqueSampleFieldValueException extends IllegalStateException
        {
            private static final long serialVersionUID = -2326486880712988387L;

            public NonUniqueSampleFieldValueException(String message)
            {
                super(message);
            }
        }

        public enum GenoType
        {
            /** 0/0 or 0 */
            REFERENCE_BOTH("0/0", "0"),
            /** 1/0 or 0/1 */
            REFERENCE_AND_ALTERNATIVE("1/0", "0/1"),
            /** 1/1 or 1 */
            ALTERNATIVE_BOTH("1", "1/1"),
            /**
             * 1/0
             */
            FIRST_ALLELE_ALTERNATIVE("1/0"),
            /**
             * 0/1
             */
            SECOND_ALLELE_ALTERNATIVE("0/1");

            private String[] matchingCodes;

            private GenoType(String... matchingCodes)
            {
                this.matchingCodes = matchingCodes;
            }

            public boolean matches(String code)
            {
                return Arrays.asList(matchingCodes)
                             .stream()
                             .anyMatch(icode -> Strings.CI.equals(icode, code));
            }
        }

        /**
         * Returns a {@link Map} of samples and the value of the given {@link SampleInfo} field, in the order of the sample columns of the file
         *
         * @param sampleInfo
         * @return
         */
        public Map<String, String> filterByField(SampleInfo sampleInfo);

        /**
         * Returns a {@link List} of all values associated to the given {@link SampleInfo} field
         * 
         * @param sampleInfo
         * @return
         */
        public List<String> filterByFieldAsValues(SampleInfo sampleInfo);

        /**
         * Returns the unique value for the given {@link SampleInfo} over all samples. If there is more than one distinct value a
         * {@link NonUniqueSampleFieldValueException}
         * is thrown.
         * 
         * @param sampleInfo
         * @return
         */
        public String filterByFieldAsUniqueValue(SampleInfo sampleInfo);

        /**
         * Returns the {@link #getSampleFields()} parsed using the given {@link #getFormat()} column. For a record of VCF 4.3 or later the values are percent
         * decoded, after the sample column has been split at the colons, so that an encoded colon never splits a value. The samples are in the order of the
         * sample columns of the file, and the fields of each in the order of the {@link #getFormat()}.
         *
         * @return
         */
        public Map<String, Map<String, String>> get();

        /**
         * Returns true if any {@link #filterByFieldAsValues(SampleInfo)} contains the given {@link GenoType}
         * 
         * @param genoType
         * @return
         */
        public boolean hasGenoType(GenoType genoType);

        public enum Allele
        {
            REFERENCE, ALTERNATIVE
        }

        /**
         * Returns the {@link Allele} depths (AD) if a unique sample is available
         * 
         * @return
         */
        public int resolveUniqueAlleleDepth(Allele allele);

        /**
         * Returns the coverage depth (DP)
         * 
         * @return
         */
        public int resolveUniqueCoverageDepth();

    }

    /**
     * Parses the {@link #getSampleFields()} using the {@link #getFormat()}. For a record of VCF 4.3 or later the values are percent decoded, after the sample
     * column has been split at the colons, so that an encoded colon never splits a value. For a record of an older version the values stay as they are.
     * {@link #getSampleFields()} itself stays raw.
     *
     * @return
     */
    public SampleFields parseSampleFields()
    {
        List<String> formatKeys = org.omnaest.utils.StringUtils.splitToStream(this.format, ":")
                                                               .collect(Collectors.toList());
        Function<String, Map<String, String>> parsingFunction = value -> MapUtils.builder()
                                                                                 .putAll(formatKeys.stream(),
                                                                                         org.omnaest.utils.StringUtils.splitToStream(value, ":")
                                                                                                                      .map(this::decode))
                                                                                 .build();
        Map<String, Map<String, String>> sampleToSampleFieldToValue = VCFRecord.this.getSampleFields()
                                                                                    .entrySet()
                                                                                    .stream()
                                                                                    .collect(VCFRecord.toOrderedMap(entry -> entry.getKey(),
                                                                                                                    entry -> parsingFunction.apply(entry.getValue())));

        return new SampleFields() {

            @Override
            public Map<String, Map<String, String>> get()
            {
                return sampleToSampleFieldToValue;
            }

            @Override
            public String filterByFieldAsUniqueValue(SampleInfo sampleInfo)
            {
                List<String> sampleFieldValues = this.filterByFieldAsValues(sampleInfo);
                if (sampleFieldValues.size() > 1)
                {
                    throw new NonUniqueSampleFieldValueException(sampleInfo + "->" + sampleFieldValues.stream()
                                                                                                      .collect(Collectors.joining(",")));
                }
                return sampleFieldValues.stream()
                                        .findFirst()
                                        .orElse(null);
            }

            @Override
            public List<String> filterByFieldAsValues(SampleInfo sampleInfo)
            {
                return this.filterByField(sampleInfo)
                           .values()
                           .stream()
                           .distinct()
                           .collect(Collectors.toList());
            }

            @Override
            public boolean hasGenoType(GenoType genoType)
            {
                return this.filterByFieldAsValues(SampleInfo.GT)
                           .stream()
                           .anyMatch(code -> genoType.matches(code));
            }

            @Override
            public Map<String, String> filterByField(SampleInfo sampleInfo)
            {
                return this.get()
                           .entrySet()
                           .stream()
                           .filter(entry -> entry != null && entry.getKey() != null && entry.getValue() != null && entry.getValue()
                                                                                                                        .get(sampleInfo.toString()) != null)
                           .collect(VCFRecord.toOrderedMap(entry -> entry.getKey(), entry -> entry.getValue()
                                                                                                  .get(sampleInfo.toString())));
            }

            @Override
            public int resolveUniqueAlleleDepth(Allele allele)
            {
                String alleleCode = Allele.REFERENCE.equals(allele) ? VCFRecord.this.getReference() : VCFRecord.this.getAlternativeAlleles();
                return this.getAlleleToUniqueAlleleDepths()
                           .getOrDefault(alleleCode, 0);
            }

            @Override
            public int resolveUniqueCoverageDepth()
            {
                return NumberUtils.toInt(this.filterByFieldAsUniqueValue(SampleInfo.DP));
            }

            private Map<String, Integer> getAlleleToUniqueAlleleDepths()
            {
                List<Integer> values = org.omnaest.utils.StringUtils.splitToStream(this.filterByFieldAsUniqueValue(SampleInfo.AD), ",")
                                                                    .map(value -> NumberUtils.toInt(value))
                                                                    .collect(Collectors.toList());
                List<String> keys = org.omnaest.utils.StringUtils.splitToStream(this.filterByFieldAsUniqueValue(SampleInfo.AB), ",")
                                                                 .collect(Collectors.toList());

                return MapUtils.builder()
                               .putAll(keys, values)
                               .build();
            }

        };
    }

    /**
     * Returns the {@link #getInfo()} in a parsed format. For records of VCF 4.3 or later the values are percent decoded, after the INFO text has been split at
     * the semicolons and equals signs, so that an encoded separator never splits a value. The reads built on it decode alike: {@link #getInfo(AdditionalInfo)},
     * {@link #getInfoValue(AdditionalInfo)}, {@link #hasInfo(AdditionalInfo)} and the reads based on those.<br>
     * <br>
     * An INFO column that is exactly the missing value {@value #DOT} has no keys, so the result is empty, for the records of every version. Only the column
     * that is exactly {@value #DOT} counts: it is not trimmed, and a {@value #DOT} next to other keys, like in <code>DB;.</code>, is a key like any other.
     * {@link #getInfo()} still returns the {@value #DOT} text.
     *
     * @see #getInfo(AdditionalInfo)
     * @return
     */
    public Map<String, String> parseInfo()
    {
        Map<String, String> retmap = this.parseRawInfo();
        retmap.replaceAll((key, value) -> this.decode(value));
        return retmap;
    }

    /**
     * Like {@link Collectors#toMap(Function, Function)}, but the {@link Map} keeps the order of the elements. A null value fails with a
     * {@link NullPointerException}, as there. The keys here come from the keys of a {@link Map}, so the merge function, which fails on a duplicate key as
     * {@link Collectors#toMap(Function, Function)} does, is never called.
     */
    private static <T, K, U> Collector<T, ?, Map<K, U>> toOrderedMap(Function<? super T, ? extends K> keyMapper, Function<? super T, ? extends U> valueMapper)
    {
        return Collectors.toMap(keyMapper, valueMapper, (first, second) ->
        {
            throw new IllegalStateException("Duplicate key (attempted merging values " + first + " and " + second + ")");
        }, LinkedHashMap::new);
    }

    private String decode(String value)
    {
        if (this.version == null || !this.version.isPercentEncoded() || value == null)
        {
            return value;
        }
        return PERCENT_CODE_PATTERN.matcher(value)
                                   .replaceAll(match -> Matcher.quoteReplacement(String.valueOf((char) Integer.parseInt(match.group(1), 16))));
    }

    /** the INFO keys and their undecoded values, which is no key at all for a blank column and for the missing value {@value #DOT} */
    private Map<String, String> parseRawInfo()
    {
        Map<String, String> retmap = new LinkedHashMap<>();

        if (StringUtils.isNotBlank(this.info) && !DOT.equals(this.info))
        {
            String[] pairs = StringUtils.split(this.info, SEMICOLON);
            if (pairs != null)
            {
                for (String pair : pairs)
                {
                    String[] keyAndValue = StringUtils.splitPreserveAllTokens(pair, "=");
                    if (keyAndValue != null && keyAndValue.length >= 1)
                    {
                        retmap.put(keyAndValue[0], keyAndValue.length >= 2 ? keyAndValue[1] : null);
                    }
                }
            }
        }

        return retmap;
    }

    public enum AdditionalInfo
    {
        Gene, ANN, LOF, AA, AC, AF, AN, BQ, CIGAR, DB, DP, END, H2, H3, MQ, MQ0, NS, SB, SOMATIC, VALIDATED, VE, CSQ, MAF, MAC, MA, CLIN_risk_factor, CLIN_benign, CLIN_likely_benign, CLIN_uncertain_significance, CLIN_histocompatibility, CLIN_not_provided, CLIN_association, CLIN_pathogenic, CLIN_likely_pathogenic, CLIN_drug_response, CLIN_other, CLIN_confers_sensitivity, CLIN_protective,
        /* dbSNP */
        GENEINFO, RS,
        /* structural variants */
        SVLEN, SVCLAIM
    }

    public enum Annotation
    {
        Allele, Annotation, Annotation_Impact, Gene_Name, Gene_ID, Feature_Type, Feature_ID, Transcript_BioType, Rank
    }

    public enum SampleInfo
    {
        /** Order of alleles */
        AB,
        /** Log odds of allele being real vs. due to sequencing error (in order specified by AB */
        LOD, IDL,
        /** Number of reads aligned to forward strand */
        FC,
        /** Number of small deletions at this location */
        DEL,
        /** Total Read Depth in Sample */
        DP, PW, MDL, MDM, LDR, MDR,
        /** Genotype */
        GT, AD, GQ, MQ0, MMQS, LDF, QS, PWR, MMQ,
        /** Number of small insertions at this location */
        INS, PWF
    }

    /**
     * Returns the value of the given INFO key via {@link #parseInfo()}, so for a record of VCF 4.3 or later it is percent decoded. {@link #getInfo()} is the
     * raw text.
     *
     * @param additionalInfo
     * @return the value, or null if the key is missing or has no value
     */
    public String getInfo(AdditionalInfo additionalInfo)
    {
        return this.parseInfo()
                   .get(additionalInfo.name());
    }

    /**
     * Similar to {@link #getInfo(AdditionalInfo)} but returns an {@link Optional}. The value is percent decoded for a record of VCF 4.3 or later.
     * 
     * @param additionalInfo
     * @return
     */
    public Optional<String> getInfoValue(AdditionalInfo additionalInfo)
    {
        return Optional.ofNullable(this.getInfo(additionalInfo));
    }

    /**
     * Returns true, if the given {@link AdditionalInfo} exists in the record. Note: the {@link #getInfo()} function might still return null and the
     * {@link #getInfoValue(AdditionalInfo)} function might still return an empty {@link Optional} for the {@link AdditionalInfo} key, if only the key is
     * present in the record without any value.
     * 
     * @param additionalInfo
     * @return
     */
    public boolean getInfoExists(AdditionalInfo additionalInfo)
    {
        return this.parseInfo()
                   .containsKey(additionalInfo.name());
    }

    /**
     * Similar to {@link #getInfoTokens(AdditionalInfo, char)} with the pipe '|' as separator.
     * 
     * @param additionalInfo
     * @return
     */
    public List<String> getInfoTokens(AdditionalInfo additionalInfo)
    {
        return this.getInfoTokens(additionalInfo, '|');
    }

    /**
     * Returns the n-th value of {@link #getInfoTokens(AdditionalInfo)}. index=0,1,2,...
     * 
     * @param additionalInfo
     * @param valueIndex
     * @return
     */
    public Optional<String> getInfoTokensValue(AdditionalInfo additionalInfo, int valueIndex)
    {
        return ListUtils.optionalFirst(this.getInfoTokens(additionalInfo));
    }

    /**
     * Returns info groups separated by comma (','). The tokens of a group are percent decoded for a record of VCF 4.3 or later, after the splitting.
     *
     * @param additionalInfo
     * @param valueIndex
     * @return
     */
    public Stream<InfoTokenGroup> getInfoTokenGroups(AdditionalInfo additionalInfo)
    {
        return this.getInfoTokenGroups(additionalInfo, ',');
    }

    public Stream<InfoTokenGroup> getInfoTokenGroups(AdditionalInfo additionalInfo, char separator)
    {
        return this.getInfoTokenGroups(additionalInfo, separator, '|');
    }

    public Stream<InfoTokenGroup> getInfoTokenGroups(AdditionalInfo additionalInfo, char groupSeparator, char tokenSeparator)
    {
        return Optional.ofNullable(StringUtils.splitPreserveAllTokens(this.getRawInfoValue(additionalInfo), groupSeparator))
                       .map(Arrays::asList)
                       .orElse(Collections.emptyList())
                       .stream()
                       .map(groupInfo ->
                       {
                           List<String> subInfoTokens = this.getInfoTokens(groupInfo, tokenSeparator);
                           return new InfoTokenGroup() {
                               @Override
                               public Optional<String> getValueAt(int index)
                               {
                                   return Optional.ofNullable(subInfoTokens)
                                                  .filter(tokens -> tokens.size() >= index + 1)
                                                  .map(tokens -> tokens.get(index));
                               }
                           };
                       });
    }

    public static interface InfoTokenGroup
    {
        public Optional<String> getValueAt(int index);
    }

    /**
     * Returns the value of the given INFO key as tokens separated by the given {@link Character}. The value is split first and each token is percent decoded
     * afterwards for a record of VCF 4.3 or later, so that an encoded separator never splits a token.
     *
     * @param additionalInfo
     * @param separator
     * @return
     */
    public List<String> getInfoTokens(AdditionalInfo additionalInfo, char separator)
    {
        return this.getInfoTokens(this.getRawInfoValue(additionalInfo), separator);
    }

    private String getRawInfoValue(AdditionalInfo additionalInfo)
    {
        return this.parseRawInfo()
                   .get(additionalInfo.name());
    }

    /** splits the raw value first and decodes each token afterwards, so that an encoded separator never splits a token */
    private List<String> getInfoTokens(String rawValue, char separator)
    {
        return Optional.ofNullable(StringUtils.splitPreserveAllTokens(rawValue, separator))
                       .map(Arrays::asList)
                       .orElse(Collections.emptyList())
                       .stream()
                       .map(this::decode)
                       .collect(Collectors.toList());
    }

    /**
     * Returns the gene from the {@link #getInfo(AdditionalInfo)} with the {@link AdditionalInfo#Gene} token if possible, otherwise returns null
     * <br>
     * <br>
     * Example: "BHMT"
     * 
     * @return
     */
    public String getGene()
    {
        String gene = StringUtils.upperCase(org.omnaest.utils.StringUtils.splitToStream(this.getInfo(AdditionalInfo.Gene), "/")
                                                                         .findFirst()
                                                                         .orElse(null));
        if (StringUtils.isBlank(gene))
        {
            gene = StringUtils.upperCase(this.getAnnotation()
                                             .get("Gene_Name"));
        }
        return gene;
    }

    public boolean hasGene()
    {
        return StringUtils.isNotBlank(this.getGene());
    }

    public String getAnnotation(Annotation annotation)
    {
        return this.getAnnotation()
                   .get(annotation.name());
    }

    public Map<String, String> getAnnotation()
    {
        Map<String, String> retmap = Collections.emptyMap();

        String annotation = this.getInfo(AdditionalInfo.ANN);
        if (StringUtils.isNotBlank(annotation))
        {
            List<String> headers = Arrays.asList("Allele", "Annotation", "Annotation_Impact", "Gene_Name", "Gene_ID", "Feature_Type", "Feature_ID",
                                                 "Transcript_BioType", "Rank", "HGVS.c", "HGVS.p", "cDNA.pos / cDNA.length", "CDS.pos / CDS.length",
                                                 "AA.pos / AA.length", "Distance", "ERRORS / WARNINGS / INFO");

            retmap = StreamUtils.merge2(headers.stream(), org.omnaest.utils.StringUtils.splitToStream(annotation, "|"))
                                .filter(element -> element.getFirst() != null)
                                .filter(element -> element.getSecond() != null)
                                .collect(CollectorUtils.toMapByBiElement(() -> new LinkedHashMap<>()));
        }

        return retmap;
    }

    public double getLossOfFunctionPrediction()
    {
        return NumberUtils.toDouble(this.getLossOfFunctionPredictionInfo()
                                        .get("Percent_of_transcripts_affected"));
    }

    public Map<String, String> getLossOfFunctionPredictionInfo()
    {
        Map<String, String> retmap = Collections.emptyMap();

        String lossOfFunctionField = this.getInfo(AdditionalInfo.LOF);
        if (StringUtils.isNotBlank(lossOfFunctionField))
        {
            List<String> headers = Arrays.asList("Gene_Name", "Gene_ID", "Number_of_transcripts_in_gene", "Percent_of_transcripts_affected");

            lossOfFunctionField = lossOfFunctionField.replaceAll("^\\(", "")
                                                     .replaceAll("\\)$", "");
            retmap = StreamUtils.merge2(headers.stream(), org.omnaest.utils.StringUtils.splitToStream(lossOfFunctionField, "|"))
                                .filter(element -> element.getFirst() != null)
                                .filter(element -> element.getSecond() != null)
                                .collect(CollectorUtils.toMapByBiElement(() -> new LinkedHashMap<>()));
        }

        return retmap;
    }

    @Override
    public String toString()
    {
        return "VCFRecord [chromosome=" + this.chromosome + ", position=" + this.position + ", id=" + this.id + ", reference=" + this.reference
               + ", alternativeAlleles=" + this.alternativeAlleles + ", quality=" + this.quality + ", filter=" + this.filter + ", info=" + this.info
               + ", format=" + this.format + ", sampleFields=" + this.sampleFields + ", version=" + this.version + "]";
    }

    public boolean hasInfo(AdditionalInfo additionalInfo)
    {
        return this.getInfo(additionalInfo) != null;
    }

    public long getPositionAsLong()
    {
        return NumberUtils.toLong(this.getPosition());
    }

    public boolean hasInsertion()
    {
        int referenceLength = this.getReference()
                                  .length();
        return org.omnaest.utils.StringUtils.splitToStream(this.getAlternativeAlleles(), ",")
                                            .map(String::trim)
                                            .mapToInt(String::length)
                                            .anyMatch(alleleLength -> alleleLength > referenceLength);
    }

    public boolean hasDeletion()
    {
        int referenceLength = this.getReference()
                                  .length();
        return org.omnaest.utils.StringUtils.splitToStream(this.getAlternativeAlleles(), ",")
                                            .map(String::trim)
                                            .mapToInt(String::length)
                                            .anyMatch(alleleLength -> alleleLength < referenceLength);
    }

}
