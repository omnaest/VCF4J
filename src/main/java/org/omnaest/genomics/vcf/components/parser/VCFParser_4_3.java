package org.omnaest.genomics.vcf.components.parser;

import org.omnaest.genomics.vcf.domain.VCFVersion;

/**
 * Parser factory for VCF 4.3. The record layout is the one of VCF 4.1. Since this version values may hold percent encoded characters, which the records
 * decode on read. It handles the files of VCF 4.3 only.
 */
public class VCFParser_4_3 extends AbstractVersionedVCFParserFactory
{
    public VCFParser_4_3()
    {
        super(VCFVersion.V4_3);
    }
}
