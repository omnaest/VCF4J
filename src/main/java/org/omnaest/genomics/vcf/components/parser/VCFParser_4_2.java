package org.omnaest.genomics.vcf.components.parser;

import org.omnaest.genomics.vcf.domain.VCFVersion;

/**
 * Parser factory for VCF 4.2. The record layout is the one of VCF 4.1, so only the handled version differs. It handles the files of VCF 4.2 only.
 */
public class VCFParser_4_2 extends AbstractVersionedVCFParserFactory
{
    public VCFParser_4_2()
    {
        super(VCFVersion.V4_2);
    }
}
