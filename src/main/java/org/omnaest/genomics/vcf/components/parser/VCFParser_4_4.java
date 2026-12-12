package org.omnaest.genomics.vcf.components.parser;

import org.omnaest.genomics.vcf.domain.VCFVersion;

/**
 * Parser factory for VCF 4.4. The record layout is the one of VCF 4.1, and values are percent encoded as since VCF 4.3.<br>
 * <br>
 * It handles the files of VCF 4.4 and, as the newest parser, the files of any newer VCF 4.x like VCFv4.5 or VCFv4.10, which are read with the rules of VCF 4.4.
 */
public class VCFParser_4_4 extends AbstractVersionedVCFParserFactory
{
    public VCFParser_4_4()
    {
        super(VCFVersion.V4_4);
    }
}
