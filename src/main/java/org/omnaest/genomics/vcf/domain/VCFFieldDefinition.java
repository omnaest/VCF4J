package org.omnaest.genomics.vcf.domain;

/**
 * Definition of a field given by an ##INFO or ##FORMAT header line
 */
public interface VCFFieldDefinition
{
    public String getId();

    public String getNumber();

    public String getType();

    public String getDescription();
}
