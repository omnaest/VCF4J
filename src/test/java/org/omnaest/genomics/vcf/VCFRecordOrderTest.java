package org.omnaest.genomics.vcf;

import static org.junit.Assert.assertEquals;

import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;

import org.junit.Test;
import org.omnaest.genomics.vcf.domain.VCFData;
import org.omnaest.genomics.vcf.domain.VCFData.GenomeApplicator.ChromosomeAndPositionReplacement;
import org.omnaest.genomics.vcf.domain.VCFData.Replacements;
import org.omnaest.genomics.vcf.domain.VCFRecord;

/**
 * The order of the records of a {@link VCFData} from {@link VCFUtils.VCFReader#parse()}, as the data lines of the file give it.<br>
 * <br>
 * Rules:
 * <ul>
 * <li>{@link VCFData#getRecords()} returns the records in the order of the data lines, also if the records of a chromosome are not contiguous.</li>
 * <li>{@link VCFData.GenomeApplicator#getPositionToReplacements()} lists the chromosomes in the order of their first record, the key being the chromosome in
 * upper case without "CHR".</li>
 * <li>{@link VCFData.GenomeApplicator#getPositionToReplacementForChromosome(String)} finds every record of a chromosome, also the ones that are not
 * contiguous in the file, and orders the positions ascending.</li>
 * </ul>
 * The positions of the files here are all different, so that a record is told from another by its position alone.
 */
public class VCFRecordOrderTest
{
    private static final String HEADER      = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA00001\n";

    /**
     * The chromosomes 2, X, 2, 1, X: 2 and X are not contiguous, the positions of 2 and of X are not ascending in the file, and the first-occurrence order of
     * the chromosomes (2, X, 1) is none of the ascending order (1, 2, X), which a hash table of the names gives as well.
     */
    private static final String INTERLEAVED = HEADER + "chr2\t300\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n" + "ChrX\t400\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n"
                                              + "2\t100\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n" + "chr1\t50\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n" + "chrx\t200\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n";

    private static VCFData parse(String content)
    {
        return VCFUtils.read()
                       .from(content)
                       .parse();
    }

    private static List<String> positionsOf(VCFData vcfData)
    {
        return vcfData.getRecords()
                      .map(VCFRecord::getPosition)
                      .collect(Collectors.toList());
    }

    @Test
    public void testRecordsAreInTheOrderOfTheDataLinesForInterleavedChromosomes() throws Exception
    {
        VCFData vcfData = parse(INTERLEAVED);

        assertEquals(Arrays.asList("300", "400", "100", "50", "200"), positionsOf(vcfData));
        assertEquals(Arrays.asList("chr2", "ChrX", "2", "chr1", "chrx"), vcfData.getRecords()
                                                                                .map(VCFRecord::getChromosome)
                                                                                .collect(Collectors.toList()));
    }

    @Test
    public void testRecordsCanBeReadRepeatedlyInTheSameOrder() throws Exception
    {
        VCFData vcfData = parse(INTERLEAVED);

        assertEquals(positionsOf(vcfData), positionsOf(vcfData));
    }

    @Test
    public void testRecordsOfASingleChromosomeStayInTheOrderOfTheFile() throws Exception
    {
        VCFData vcfData = parse(HEADER //
                                + "1\t30\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n" //
                                + "1\t10\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n" //
                                + "1\t20\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n");

        assertEquals(Arrays.asList("30", "10", "20"), positionsOf(vcfData));
    }

    @Test
    public void testApplicatorListsTheChromosomesInTheOrderOfTheirFirstRecord() throws Exception
    {
        VCFData vcfData = parse(INTERLEAVED);

        assertEquals(Arrays.asList("2", "X", "1"), vcfData.applicator()
                                                          .getPositionToReplacements()
                                                          .map(ChromosomeAndPositionReplacement::getChromosome)
                                                          .collect(Collectors.toList()));
    }

    @Test
    public void testApplicatorFindsEveryRecordOfANonContiguousChromosome() throws Exception
    {
        VCFData vcfData = parse(INTERLEAVED);

        Map<String, List<Long>> chromosomeToPositions = vcfData.applicator()
                                                               .getPositionToReplacements()
                                                               .collect(Collectors.toMap(ChromosomeAndPositionReplacement::getChromosome,
                                                                                         replacement -> positionsOf(replacement.getPositionToReplacement())));
        assertEquals(Arrays.asList(100L, 300L), chromosomeToPositions.get("2"));
        assertEquals(Arrays.asList(200L, 400L), chromosomeToPositions.get("X"));
        assertEquals(Arrays.asList(50L), chromosomeToPositions.get("1"));

        // the lookup by the name finds the same, the case of the name does not matter
        assertEquals(Arrays.asList(100L, 300L), positionsOf(vcfData.applicator()
                                                                   .getPositionToReplacementForChromosome("2")));
        assertEquals(Arrays.asList(200L, 400L), positionsOf(vcfData.applicator()
                                                                   .getPositionToReplacementForChromosome("x")));
    }

    @Test
    public void testPositionsOfAChromosomeAreOrderedAscendingWhateverTheirHashOrder() throws Exception
    {
        // 33 and 17 share a hash bucket of a small hash table, 5 has a later one, so a hash order is none of ascending, descending or the order of the file
        VCFData vcfData = parse(HEADER //
                                + "1\t33\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n" //
                                + "1\t5\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n" //
                                + "1\t17\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n");

        assertEquals(Arrays.asList(5L, 17L, 33L), positionsOf(vcfData.applicator()
                                                                     .getPositionToReplacementForChromosome("1")));
    }

    private static List<Long> positionsOf(Map<Long, Replacements> positionToReplacement)
    {
        return positionToReplacement.keySet()
                                    .stream()
                                    .collect(Collectors.toList());
    }
}
