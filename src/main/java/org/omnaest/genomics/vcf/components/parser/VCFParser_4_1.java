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
package org.omnaest.genomics.vcf.components.parser;

import org.omnaest.genomics.vcf.domain.VCFVersion;

/**
 * Parser factory for VCF 4.1. It handles the files of VCF 4.1 and, as the oldest parser, the files of any older VCF 4.x like VCFv4.0, which are read with the
 * rules of VCF 4.1.
 */
public class VCFParser_4_1 extends AbstractVersionedVCFParserFactory
{
    /**
     * Collects the ## header lines of a file and lets the other lines pass
     */
    protected static class CommentFilter extends AbstractVersionedVCFParserFactory.CommentFilter
    {
    }

    public VCFParser_4_1()
    {
        super(VCFVersion.V4_1);
    }

}
