package org.omnaest.genomics.vcf.components;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.concurrent.atomic.AtomicLong;
import java.util.stream.Collectors;
import java.util.stream.IntStream;
import java.util.stream.Stream;

import org.junit.Test;
import org.omnaest.genomics.translator.domain.CodeAndPosition;
import org.omnaest.genomics.translator.domain.NucleicAcidCode;
import org.omnaest.genomics.vcf.VCFUtils;
import org.omnaest.genomics.vcf.domain.VCFData.GenomeApplicator;
import org.omnaest.genomics.vcf.domain.VCFData.GenomeApplicator.AlleleSpecificGenomeApplicator;
import org.omnaest.genomics.vcf.domain.VCFData.GenomeApplicator.ChromosomeAndPositionReplacement;
import org.omnaest.genomics.vcf.domain.VCFData.Replacements;

/**
 * The names of chromosomes in the lookups of {@link GenomeApplicatorImpl}, and in the grouping of the records that the lookups find them in.<br>
 * <br>
 * Rules:
 * <ul>
 * <li>One key is made of a chromosome name by {@link GenomeApplicatorImpl#normalizeChromosome(String)}: the name in upper case with every "CHR" removed. The
 * records are grouped by it, and every method that takes a chromosome name looks it up by it: {@link GenomeApplicator#getPositionToReplacementForChromosome(String)},
 * {@link AlleleSpecificGenomeApplicator#applyToChromosomeSequence(String, Stream)} and
 * {@link AlleleSpecificGenomeApplicator#applyToChromosomeCodeAndPositionSequence(String, Stream)}. So "1", "chr1", "CHR1" and "Chr1" are one chromosome.</li>
 * <li>The key is what {@link ChromosomeAndPositionReplacement#getChromosome()} returns, and the order of those is the order of the first record of each.</li>
 * <li>Names that differ in more than the prefix stay different chromosomes: "chrM" is "M" and "MT" is "MT".</li>
 * <li>A name without a record gives no replacements and leaves a sequence as it is.</li>
 * </ul>
 * The sequences here are twelve times A, and every record replaces the A at its position by a C, so the result of a lookup shows its positions.
 */
public class GenomeApplicatorImplChromosomeTest
{
    private static final String   HEADER    = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA00001\n";
    private static final String[] SPELLINGS = {"1", "chr1", "CHR1", "Chr1", "cHr1"};
    private static final String   SEQUENCE  = "AAAAAAAAAAAA";

    private static String line(String chromosome, int position)
    {
        return chromosome + "\t" + position + "\t.\tA\tC\t.\tPASS\t.\tGT\t1/1\n";
    }

    private static GenomeApplicator applicatorOf(String... lines)
    {
        return VCFUtils.read()
                       .from(HEADER + String.join("", lines))
                       .parse()
                       .applicator();
    }

    private static List<Long> positionsOf(GenomeApplicator applicator, String chromosome)
    {
        return new ArrayList<>(applicator.getPositionToReplacementForChromosome(chromosome)
                                         .keySet());
    }

    private static Stream<NucleicAcidCode> sequence()
    {
        return SEQUENCE.chars()
                       .mapToObj(code -> NucleicAcidCode.valueOf((char) code));
    }

    private static String asText(Stream<NucleicAcidCode> codes)
    {
        return codes.map(NucleicAcidCode::name)
                    .collect(Collectors.joining());
    }

    private static String applied(AlleleSpecificGenomeApplicator applicator, String chromosome)
    {
        return asText(applicator.applyToChromosomeSequence(chromosome, sequence()));
    }

    private static String appliedWithPositions(AlleleSpecificGenomeApplicator applicator, String chromosome)
    {
        AtomicLong position = new AtomicLong();
        Stream<CodeAndPosition<NucleicAcidCode>> input = sequence().map(code -> new CodeAndPosition<>(code, position.incrementAndGet()));
        List<CodeAndPosition<NucleicAcidCode>> result = applicator.applyToChromosomeCodeAndPositionSequence(chromosome, input)
                                                                  .collect(Collectors.toList());
        assertEquals(IntStream.rangeClosed(1, SEQUENCE.length())
                              .mapToObj(Long::valueOf)
                              .collect(Collectors.toList()),
                     result.stream()
                           .map(CodeAndPosition::getPosition)
                           .collect(Collectors.toList()));
        return asText(result.stream()
                            .map(CodeAndPosition::getCode));
    }

    private static List<String> keysOf(GenomeApplicator applicator)
    {
        return applicator.getPositionToReplacements()
                         .map(ChromosomeAndPositionReplacement::getChromosome)
                         .collect(Collectors.toList());
    }

    @Test
    public void testEverySpellingOfAPrefixedChromosomeResolvesTheSameInEveryLookup() throws Exception
    {
        GenomeApplicator applicator = applicatorOf(line("chr1", 3), line("chr1", 9));

        for (String spelling : SPELLINGS)
        {
            assertEquals(spelling, Arrays.asList(3L, 9L), positionsOf(applicator, spelling));
            assertEquals(spelling, "AACAAAAACAAA", applied(applicator.usingPrimaryAllele(), spelling));
            assertEquals(spelling, "AACAAAAACAAA", applied(applicator.usingSecondaryAllele(), spelling));
            assertEquals(spelling, "AACAAAAACAAA", applied(applicator.usingAllele(0), spelling));
            assertEquals(spelling, "AACAAAAACAAA", appliedWithPositions(applicator.usingPrimaryAllele(), spelling));
        }
    }

    @Test
    public void testEverySpellingOfAChromosomeWithoutPrefixResolvesTheSameInEveryLookup() throws Exception
    {
        GenomeApplicator applicator = applicatorOf(line("1", 3), line("1", 9));

        for (String spelling : SPELLINGS)
        {
            assertEquals(spelling, Arrays.asList(3L, 9L), positionsOf(applicator, spelling));
            assertEquals(spelling, "AACAAAAACAAA", applied(applicator.usingPrimaryAllele(), spelling));
            assertEquals(spelling, "AACAAAAACAAA", appliedWithPositions(applicator.usingSecondaryAllele(), spelling));
        }
    }

    @Test
    public void testSpellingsOfOneChromosomeInTheFileAreOneGroupInTheOrderOfTheFile() throws Exception
    {
        GenomeApplicator applicator = applicatorOf(line("chr1", 3), line("1", 9), line("CHR1", 6), line("Chr1", 12));

        assertEquals(Arrays.asList("1"), keysOf(applicator));
        assertEquals(Arrays.asList(3L, 6L, 9L, 12L), positionsOf(applicator, "chr1"));
        assertEquals("AACAACAACAAC", applied(applicator.usingPrimaryAllele(), "1"));
    }

    @Test
    public void testChrMAndMtAreDifferentChromosomes() throws Exception
    {
        GenomeApplicator applicator = applicatorOf(line("chrM", 2), line("MT", 5));

        assertEquals(Arrays.asList("M", "MT"), keysOf(applicator));
        for (String spelling : new String[] {"M", "chrM", "CHRM", "m"})
        {
            assertEquals(spelling, Arrays.asList(2L), positionsOf(applicator, spelling));
            assertEquals(spelling, "ACAAAAAAAAAA", applied(applicator.usingPrimaryAllele(), spelling));
        }
        for (String spelling : new String[] {"MT", "mt", "chrMT", "CHRMT"})
        {
            assertEquals(spelling, Arrays.asList(5L), positionsOf(applicator, spelling));
            assertEquals(spelling, "AAAACAAAAAAA", appliedWithPositions(applicator.usingPrimaryAllele(), spelling));
        }
    }

    @Test
    public void testChrUnContigIsFoundWithAndWithoutItsPrefix() throws Exception
    {
        GenomeApplicator applicator = applicatorOf(line("chrUn_gl000220", 4));

        assertEquals(Arrays.asList("UN_GL000220"), keysOf(applicator));
        for (String spelling : new String[] {"chrUn_gl000220", "CHRUN_GL000220", "Un_gl000220", "UN_GL000220"})
        {
            assertEquals(spelling, Arrays.asList(4L), positionsOf(applicator, spelling));
            assertEquals(spelling, "AAACAAAAAAAA", applied(applicator.usingPrimaryAllele(), spelling));
        }
    }

    @Test
    public void testNameWithChrBeyondItsPrefixLosesItEverywhere() throws Exception
    {
        GenomeApplicator applicator = applicatorOf(line("HSCHR6_MHC_COX", 7), line("chromosome1", 8));

        assertEquals(Arrays.asList("HS6_MHC_COX", "OMOSOME1"), keysOf(applicator));
        for (String spelling : new String[] {"HSCHR6_MHC_COX", "hschr6_mhc_cox", "HS6_MHC_COX"})
        {
            assertEquals(spelling, Arrays.asList(7L), positionsOf(applicator, spelling));
            assertEquals(spelling, "AAAAAACAAAAA", applied(applicator.usingPrimaryAllele(), spelling));
        }
        assertEquals(Arrays.asList(8L), positionsOf(applicator, "chromosome1"));
        assertEquals(Arrays.asList(8L), positionsOf(applicator, "CHROMOSOME1"));
    }

    @Test
    public void testKeyOfEveryChromosomeIsWhatGetChromosomeReturnsAndIsFoundByTheEntryItself() throws Exception
    {
        GenomeApplicator applicator = applicatorOf(line("chr1", 1), line("ChrX", 2), line("chrM", 3), line("MT", 4), line("chrUn_gl000220", 5),
                                                   line("HSCHR6_MHC_COX", 6), line("2", 7), line("CCHRHR", 8));

        assertEquals(Arrays.asList("1", "X", "M", "MT", "UN_GL000220", "HS6_MHC_COX", "2", "CHR"), keysOf(applicator));

        // each entry gives its own records, also the key "CHR" of the name "CCHRHR" whose own key would be ""
        Map<String, List<Long>> keyToPositions = applicator.getPositionToReplacements()
                                                           .collect(Collectors.toMap(ChromosomeAndPositionReplacement::getChromosome,
                                                                                     entry -> new ArrayList<>(entry.getPositionToReplacement()
                                                                                                                   .keySet())));
        assertEquals(Arrays.asList(1L), keyToPositions.get("1"));
        assertEquals(Arrays.asList(2L), keyToPositions.get("X"));
        assertEquals(Arrays.asList(3L), keyToPositions.get("M"));
        assertEquals(Arrays.asList(4L), keyToPositions.get("MT"));
        assertEquals(Arrays.asList(5L), keyToPositions.get("UN_GL000220"));
        assertEquals(Arrays.asList(6L), keyToPositions.get("HS6_MHC_COX"));
        assertEquals(Arrays.asList(7L), keyToPositions.get("2"));
        assertEquals(Arrays.asList(8L), keyToPositions.get("CHR"));

        // the name is found, but not by its key, as a key that is not stable is looked up by a name like any other
        assertEquals(Arrays.asList(8L), positionsOf(applicator, "CCHRHR"));
        assertTrue(positionsOf(applicator, "CHR").isEmpty());
    }

    @Test
    public void testNumberOfAllelesIsReadThroughTheEntries() throws Exception
    {
        assertEquals(2, applicatorOf(line("chrM", 2), line("chr1", 3)).getNumberOfAlleles());
    }

    @Test
    public void testChromosomeWithoutARecordHasNoReplacementsInEveryLookup() throws Exception
    {
        GenomeApplicator applicator = applicatorOf(line("chr1", 3));

        for (String name : new String[] {"7", "chr7", "CHR7", "", "chr", null})
        {
            assertTrue(String.valueOf(name), positionsOf(applicator, name).isEmpty());
            assertEquals(String.valueOf(name), SEQUENCE, applied(applicator.usingPrimaryAllele(), name));
            assertEquals(String.valueOf(name), SEQUENCE, appliedWithPositions(applicator.usingPrimaryAllele(), name));
        }
    }

    @Test
    public void testNormalizedChromosome() throws Exception
    {
        for (String spelling : SPELLINGS)
        {
            assertEquals(spelling, "1", GenomeApplicatorImpl.normalizeChromosome(spelling));
        }
        assertEquals("X", GenomeApplicatorImpl.normalizeChromosome("chrX"));
        assertEquals("M", GenomeApplicatorImpl.normalizeChromosome("chrM"));
        assertEquals("MT", GenomeApplicatorImpl.normalizeChromosome("MT"));
        assertEquals("UN_GL000220", GenomeApplicatorImpl.normalizeChromosome("chrUn_gl000220"));
        assertEquals("HS6_MHC_COX", GenomeApplicatorImpl.normalizeChromosome("HSCHR6_MHC_COX"));
        assertEquals("OMOSOME1", GenomeApplicatorImpl.normalizeChromosome("chromosome1"));
        assertEquals("CHR", GenomeApplicatorImpl.normalizeChromosome("CCHRHR"));
        assertEquals("1_1", GenomeApplicatorImpl.normalizeChromosome("chr1_chr1"));
        assertEquals("", GenomeApplicatorImpl.normalizeChromosome("chr"));
        assertEquals("", GenomeApplicatorImpl.normalizeChromosome(""));
        assertNull(GenomeApplicatorImpl.normalizeChromosome(null));
    }
}
