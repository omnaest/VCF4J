package org.omnaest.genomics.vcf.components.header;

import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import org.omnaest.genomics.vcf.domain.VCFFieldDefinition;

/**
 * Parses the values of ##INFO and ##FORMAT header lines, like <code>&lt;ID=DP,Number=1,Type=Integer,Description="Total Depth"&gt;</code>, into
 * {@link VCFFieldDefinition}s.<br>
 * <br>
 * Inside a quoted value the escaped quote (<code>\"</code>) is read as a quote and the escaped backslash (<code>\\</code>) as a backslash. Any other
 * backslash stays as it is. This holds for the files of every version.
 */
public final class VCFFieldDefinitionParser
{
    /** key=value pairs of a structured header line; a quoted value may hold commas and escaped quotes */
    private static final Pattern ATTRIBUTE_PATTERN = Pattern.compile("([^=,<>\\s]+)=(?:\"((?:[^\"\\\\]++|\\\\.)*+)\"|([^,>]*))");

    private VCFFieldDefinitionParser()
    {
        super();
    }

    /**
     * Returns the {@link VCFFieldDefinition}s by their ID, in the order of the given definitions. A definition without an ID is skipped. If an ID is defined
     * more than once, the later definition replaces the earlier one, which keeps its position.
     *
     * @param definitions
     *            the values of the header lines, may be null
     * @return an unmodifiable {@link Map}, which is never null and empty if there are no definitions
     */
    public static Map<String, VCFFieldDefinition> parse(List<String> definitions)
    {
        Map<String, VCFFieldDefinition> idToDefinition = new LinkedHashMap<>();
        if (definitions != null)
        {
            for (String definition : definitions)
            {
                VCFFieldDefinition fieldDefinition = parseSingle(definition);
                if (fieldDefinition != null)
                {
                    idToDefinition.put(fieldDefinition.getId(), fieldDefinition);
                }
            }
        }
        return Collections.unmodifiableMap(idToDefinition);
    }

    private static VCFFieldDefinition parseSingle(String definition)
    {
        if (definition == null)
        {
            return null;
        }

        Map<String, String> attributes = new LinkedHashMap<>();
        String attributeText = definition.trim();
        Matcher matcher = ATTRIBUTE_PATTERN.matcher(attributeText.startsWith("<") ? attributeText.substring(1) : attributeText);
        while (matcher.find())
        {
            String quotedValue = matcher.group(2);
            attributes.put(matcher.group(1), quotedValue != null ? unescape(quotedValue) : matcher.group(3));
        }

        String id = attributes.get("ID");
        if (id == null)
        {
            return null;
        }
        return new ImmutableVCFFieldDefinition(id, attributes.get("Number"), attributes.get("Type"), attributes.get("Description"));
    }

    /** replaces \" by " and \\ by \ in a single pass, so that \\" is a backslash followed by the end of the value, and leaves other backslashes untouched */
    private static String unescape(String quotedValue)
    {
        StringBuilder result = new StringBuilder(quotedValue.length());
        for (int ii = 0; ii < quotedValue.length(); ii++)
        {
            char character = quotedValue.charAt(ii);
            boolean escapes = character == '\\' && ii + 1 < quotedValue.length() && isEscapable(quotedValue.charAt(ii + 1));
            result.append(escapes ? quotedValue.charAt(++ii) : character);
        }
        return result.toString();
    }

    private static boolean isEscapable(char character)
    {
        return character == '"' || character == '\\';
    }

    private record ImmutableVCFFieldDefinition(String id, String number, String type, String description) implements VCFFieldDefinition {
        @Override
        public String getId()
        {
            return this.id;
        }

        @Override
        public String getNumber()
        {
            return this.number;
        }

        @Override
        public String getType()
        {
            return this.type;
        }

        @Override
        public String getDescription()
        {
            return this.description;
        }
    }
}
