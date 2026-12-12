package org.omnaest.genomics.vcf.components;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import org.junit.Test;
import org.omnaest.genomics.translator.domain.NucleicAcidCode;
import org.omnaest.genomics.vcf.VCFUtils;
import org.omnaest.genomics.vcf.components.GenomeApplicatorImpl.ReplacementsImpl;
import org.omnaest.genomics.vcf.domain.VCFData;
import org.omnaest.genomics.vcf.domain.VCFData.Replacements;
import org.omnaest.utils.element.lar.UnaryLeftAndRight;

/**
 * The order of the replacements of {@link GenomeApplicatorImpl}.<br>
 * <br>
 * Rules:
 * <ul>
 * <li>The replacements of an allele are returned in the order in which they were added, which is the order of the records of the file. Two equal
 * replacements are one replacement.</li>
 * <li>An allele without a replacement has none, and a maximum allele index of -1 for none at all.</li>
 * <li>The same holds for the replacements which are read from a file by {@link VCFUtils}: several records on a position give the replacements of its
 * alleles in the order of the file.</li>
 * </ul>
 */
public class GenomeApplicatorImplTest
{
    private static UnaryLeftAndRight<NucleicAcidCode> replacement(NucleicAcidCode left, NucleicAcidCode right)
    {
        return new UnaryLeftAndRight<>(left, right);
    }

    private static List<String> asTexts(Iterable<UnaryLeftAndRight<NucleicAcidCode>> replacements)
    {
        List<String> texts = new ArrayList<>();
        for (UnaryLeftAndRight<NucleicAcidCode> replacement : replacements)
        {
            texts.add(replacement.getLeft() + ">" + replacement.getRight());
        }
        return texts;
    }

    @Test
    public void testReplacementsOfAnAlleleAreInTheOrderTheyWereAdded() throws Exception
    {
        ReplacementsImpl replacements = new ReplacementsImpl();
        // the codes are enum constants, whose hash is not the same from one run to the next, so only an insertion ordered set keeps this order every time
        replacements.addReplacementForAllele(0, replacement(NucleicAcidCode.T, NucleicAcidCode.G));
        replacements.addReplacementForAllele(0, replacement(NucleicAcidCode.A, NucleicAcidCode.C));
        replacements.addReplacementForAllele(0, replacement(NucleicAcidCode.G, NucleicAcidCode.T));
        replacements.addReplacementForAllele(0, replacement(NucleicAcidCode.C, NucleicAcidCode.A));
        replacements.addReplacementForAllele(0, replacement(NucleicAcidCode.A, NucleicAcidCode.G));
        replacements.addReplacementForAllele(0, replacement(NucleicAcidCode.C, NucleicAcidCode.T));
        replacements.addReplacementForAllele(1, replacement(NucleicAcidCode.G, NucleicAcidCode.A));

        assertEquals(Arrays.asList("T>G", "A>C", "G>T", "C>A", "A>G", "C>T"), asTexts(replacements.getReplacementForAllele(0)));
        assertEquals(Arrays.asList("G>A"), asTexts(replacements.getReplacementForAllele(1)));
    }

    @Test
    public void testEqualReplacementsAreOneReplacement() throws Exception
    {
        ReplacementsImpl replacements = new ReplacementsImpl();
        replacements.addReplacementForAllele(0, replacement(NucleicAcidCode.A, NucleicAcidCode.C));
        replacements.addReplacementForAllele(0, replacement(NucleicAcidCode.G, NucleicAcidCode.T));
        replacements.addReplacementForAllele(0, replacement(NucleicAcidCode.A, NucleicAcidCode.C));

        assertEquals(Arrays.asList("A>C", "G>T"), asTexts(replacements.getReplacementForAllele(0)));
        assertTrue(replacements.getReplacementForAllele(0)
                               .contains(replacement(NucleicAcidCode.G, NucleicAcidCode.T)));
    }

    @Test
    public void testAlleleWithoutAReplacement() throws Exception
    {
        ReplacementsImpl replacements = new ReplacementsImpl();
        assertEquals(-1, replacements.getMaxAlleleIndex());
        assertNull(replacements.getReplacementForAllele(0));

        replacements.addReplacementForAllele(1, replacement(NucleicAcidCode.A, NucleicAcidCode.C));

        assertEquals(1, replacements.getMaxAlleleIndex());
        assertNull(replacements.getReplacementForAllele(0));
        assertTrue(replacements.hasReplacementForAllele(1));
        assertFalse(replacements.hasReplacementForAllele(0));
    }

    @Test
    public void testSeveralRecordsOnAPositionGiveTheirReplacementsInTheOrderOfTheFile() throws Exception
    {
        // 1/1 puts the replacement of a record on both alleles
        String content = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA00001\n" //
                         + "1\t7\t.\tT\tG\t.\tPASS\t.\tGT\t1/1\n" //
                         + "1\t7\t.\tA\tC\t.\tPASS\t.\tGT\t1/1\n" //
                         + "1\t7\t.\tG\tT\t.\tPASS\t.\tGT\t1/1\n" //
                         + "1\t7\t.\tC\tA\t.\tPASS\t.\tGT\t1/1\n" //
                         + "1\t7\t.\tA\tG\t.\tPASS\t.\tGT\t1/1\n" //
                         + "1\t7\t.\tC\tT\t.\tPASS\t.\tGT\t1/1\n";
        VCFData vcfData = VCFUtils.read()
                                  .from(content)
                                  .parse();

        Replacements replacements = vcfData.applicator()
                                           .getPositionToReplacementForChromosome("1")
                                           .get(7L);

        List<String> expected = Arrays.asList("T>G", "A>C", "G>T", "C>A", "A>G", "C>T");
        assertEquals(expected, asTexts(replacements.getReplacementForAllele(0)));
        assertEquals(expected, asTexts(replacements.getReplacementForAllele(1)));
    }
}
