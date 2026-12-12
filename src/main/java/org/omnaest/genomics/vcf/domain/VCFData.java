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

import java.util.Map;
import java.util.Set;
import java.util.stream.Stream;

import org.omnaest.genomics.translator.domain.CodeAndPosition;
import org.omnaest.genomics.translator.domain.NucleicAcidCode;
import org.omnaest.utils.element.lar.UnaryLeftAndRight;

public interface VCFData
{

    public static interface GenomeApplicator
    {
        public static interface AlleleSpecificGenomeApplicator
        {
            /**
             * Applies the {@link VCFData} to a given {@link Stream} of {@link NucleicAcidCode}s and returns the recombined {@link Stream}.<br>
             * <br>
             * This is used to apply
             * the {@link VCFData} to its reference genome to recalculate the fasta data.<br>
             * <br>
             * The chromosome is matched like in {@link GenomeApplicator#getPositionToReplacementForChromosome(String)}, so "1", "chr1", "CHR1" and "Chr1" are the
             * same chromosome.
             *
             * @param chromosome
             * @param sequence
             * @return
             */
            public Stream<NucleicAcidCode> applyToChromosomeSequence(String chromosome, Stream<NucleicAcidCode> sequence);

            /**
             * Similar to {@link #applyToChromosomeSequence(String, Stream)} but with a {@link Stream} of {@link CodeAndPosition} as data source
             * 
             * @param chromosome
             * @param sequence
             * @return
             */
            public Stream<CodeAndPosition<NucleicAcidCode>> applyToChromosomeCodeAndPositionSequence(String chromosome, Stream<CodeAndPosition<NucleicAcidCode>> sequence);

        }

        /**
         * Similar to {@link #usingAllele(int)} with value = 0
         * 
         * @return
         */
        public AlleleSpecificGenomeApplicator usingPrimaryAllele();

        /**
         * Similar to {@link #usingAllele(int)} with value = 1
         * 
         * @return
         */
        public AlleleSpecificGenomeApplicator usingSecondaryAllele();

        /**
         * If multiple alleles are found for a single position this defines which one is used
         * 
         * @param allele
         *            = 0,1,...
         * @return
         */
        public AlleleSpecificGenomeApplicator usingAllele(int allele);

        /**
         * Returns the replacements of the given chromosome by position, ordered by ascending position. The chromosome is looked up the way the records are
         * grouped by it: in upper case, with every "CHR" removed. So "1", "chr1", "CHR1" and "Chr1" give the same replacements, and so do the other methods of
         * this type that take a chromosome. A chromosome without a record gives an empty {@link Map}.
         *
         * @param chromosome
         * @return
         */
        public Map<Long, Replacements> getPositionToReplacementForChromosome(String chromosome);

        /**
         * Returns the replacements of every chromosome, in the order in which the chromosomes appear first in the file. The key of
         * {@link ChromosomeAndPositionReplacement#getChromosome()} is the chromosome in upper case, without "CHR".
         *
         * @return
         */
        public Stream<ChromosomeAndPositionReplacement> getPositionToReplacements();

        public static interface ChromosomeAndPositionReplacement
        {
            public String getChromosome();

            public Map<Long, Replacements> getPositionToReplacement();
        }

        /**
         * Returns the number of detected alleles
         * 
         * @return
         */
        public int getNumberOfAlleles();
    }

    public static interface Replacements
    {
        /**
         * Returns the replacements of the given allele in the order of the records they come from, or null if there are none
         *
         * @param allele
         * @return
         */
        public Set<UnaryLeftAndRight<NucleicAcidCode>> getReplacementForAllele(int allele);

        public int getMaxAlleleIndex();

        public boolean hasReplacementForAllele(int allele);
    }

    public static interface VCFMetaInfo
    {
        public static interface SampleInfos
        {
            public Set<String> getIds();

            public Map<String, String> getSampleInfo(String id);

        }

        /**
         * ##fileformat, the text the file declares, e.g. "VCFv4.2". Compare {@link #getVersion()}.
         *
         * @return the text, or null if the file has no ##fileformat line
         */
        public String getFileFormat();

        /**
         * ##fileDate
         * 
         * @return
         */
        public String getFileDate();

        /**
         * ##reference
         * 
         * @return
         */
        public String getReference();

        /**
         * Returns the parsed reference genome identifier if possible
         * 
         * @return
         */
        public String getParsedHumanReferenceGenome();

        /**
         * ##SAMPLE
         * 
         * @return
         */
        public SampleInfos getSampleInfos();

        /**
         * Returns the {@link VCFVersion} whose rules the file was read with, which is derived from {@link #getFileFormat()} by {@link VCFVersion#resolve(String)}.
         * This is not always the version the file declares: a file of an older VCF 4.x like VCFv4.0 is read with the rules of {@link VCFVersion#V4_1}, and a file
         * of a newer one like VCFv4.5 with those of {@link VCFVersion#V4_4}, including percent decoding. {@link #getFileFormat()} holds the declared text.<br>
         * <br>
         * Returns null only if {@link #getFileFormat()} is absent or is not a VCF 4.x format. A file read by one of the parsers of the library never has
         * that; it can only come from a custom parser registered by {@link org.omnaest.genomics.vcf.VCFUtils#getParserManager()}.
         *
         * @see #getFileFormat()
         * @return the version, or null in the case described above
         */
        public default VCFVersion getVersion()
        {
            return VCFVersion.resolve(this.getFileFormat())
                             .orElse(null);
        }

        /**
         * ##INFO lines by their ID, in the order of the file. If an ID is defined more than once, the later definition wins.
         *
         * @return an unmodifiable {@link Map}, which is never null and empty if the file has no ##INFO lines
         */
        public Map<String, VCFFieldDefinition> getInfoFields();

        /**
         * ##FORMAT lines by their ID, in the order of the file. If an ID is defined more than once, the later definition wins.
         *
         * @return an unmodifiable {@link Map}, which is never null and empty if the file has no ##FORMAT lines
         */
        public Map<String, VCFFieldDefinition> getFormatFields();
    }

    /**
     * Returns the {@link VCFRecord}s in the order of the data lines of the file. This holds also if the records of a chromosome are not contiguous: a file
     * with the chromosomes 1, 2, 1 gives the records in exactly that order. Every call returns a new {@link Stream} over the same records.
     *
     * @return
     */
    public Stream<VCFRecord> getRecords();

    /**
     * Returns the {@link GenomeApplicator} instance to apply the {@link VCFRecord}s to its reference genome
     * 
     * @return
     */
    public GenomeApplicator applicator();

    public VCFMetaInfo getMetaInfo();

}
