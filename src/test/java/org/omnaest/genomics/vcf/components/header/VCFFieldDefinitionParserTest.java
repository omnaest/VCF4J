package org.omnaest.genomics.vcf.components.header;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Map;

import org.junit.Test;
import org.omnaest.genomics.vcf.domain.VCFFieldDefinition;

/**
 * The parsing of the values of ##INFO and ##FORMAT lines, at the boundary of the parser.<br>
 * <br>
 * Rules:
 * <ul>
 * <li>The definitions come back by their ID, in the order of the input, as an unmodifiable map which is never null.</li>
 * <li>A definition without an ID is skipped. If an ID is defined more than once, the later definition wins and keeps the position of the first.</li>
 * <li>Inside a quoted value an escaped quote becomes a quote and an escaped backslash a backslash. Other backslashes stay as they are.</li>
 * </ul>
 */
public class VCFFieldDefinitionParserTest
{
    private static Map<String, VCFFieldDefinition> parse(String... definitions)
    {
        return VCFFieldDefinitionParser.parse(Arrays.asList(definitions));
    }

    private static String description(String definition)
    {
        return parse(definition).get("Q")
                                .getDescription();
    }

    @Test
    public void testAttributesOfADefinition() throws Exception
    {
        VCFFieldDefinition definition = parse("<ID=AD,Number=R,Type=Integer,Description=\"Total read depth for each allele, reference first\">").get("AD");
        assertEquals("AD", definition.getId());
        assertEquals("R", definition.getNumber());
        assertEquals("Integer", definition.getType());
        assertEquals("Total read depth for each allele, reference first", definition.getDescription());
    }

    @Test
    public void testOrderOfTheInput() throws Exception
    {
        Map<String, VCFFieldDefinition> definitions = parse("<ID=B,Number=1,Type=String,Description=\"b\">", "<ID=A,Number=1,Type=String,Description=\"a\">",
                                                            "<ID=C,Number=1,Type=String,Description=\"c\">");
        assertEquals(Arrays.asList("B", "A", "C"), new ArrayList<>(definitions.keySet()));
    }

    @Test
    public void testMissingAttributesAreNull() throws Exception
    {
        VCFFieldDefinition definition = parse("<ID=X>").get("X");
        assertEquals("X", definition.getId());
        assertNull(definition.getNumber());
        assertNull(definition.getType());
        assertNull(definition.getDescription());
    }

    @Test
    public void testNullAndEmptyInputGiveAnEmptyMap() throws Exception
    {
        assertNotNull(VCFFieldDefinitionParser.parse(null));
        assertTrue(VCFFieldDefinitionParser.parse(null)
                                           .isEmpty());
        assertTrue(VCFFieldDefinitionParser.parse(Collections.emptyList())
                                           .isEmpty());
    }

    @Test(expected = UnsupportedOperationException.class)
    public void testResultIsUnmodifiable() throws Exception
    {
        parse("<ID=A,Number=1,Type=String,Description=\"a\">").put("B", null);
    }

    @Test(expected = UnsupportedOperationException.class)
    public void testEmptyResultIsUnmodifiable() throws Exception
    {
        VCFFieldDefinitionParser.parse(null)
                                .put("B", null);
    }

    @Test
    public void testLaterInputDoesNotChangeTheResult() throws Exception
    {
        List<String> input = new ArrayList<>(Arrays.asList("<ID=A,Number=1,Type=String,Description=\"a\">"));
        Map<String, VCFFieldDefinition> definitions = VCFFieldDefinitionParser.parse(input);
        input.add("<ID=B,Number=1,Type=String,Description=\"b\">");
        assertEquals(Arrays.asList("A"), new ArrayList<>(definitions.keySet()));
    }

    @Test
    public void testDefinitionIsAnImmutableValue() throws Exception
    {
        VCFFieldDefinition first = parse("<ID=A,Number=1,Type=String,Description=\"a\">").get("A");
        VCFFieldDefinition same = parse("<ID=A,Number=1,Type=String,Description=\"a\">").get("A");
        VCFFieldDefinition other = parse("<ID=A,Number=2,Type=String,Description=\"a\">").get("A");
        assertEquals(first, same);
        assertEquals(first.hashCode(), same.hashCode());
        assertNotEquals(first, other);
    }

    @Test
    public void testDefinitionWithoutIdIsSkipped() throws Exception
    {
        Map<String, VCFFieldDefinition> definitions = parse("<Number=1,Type=String,Description=\"no id\">", "garbage", "", "<ID=A,Number=1>");
        assertEquals(Arrays.asList("A"), new ArrayList<>(definitions.keySet()));
    }

    @Test
    public void testNullDefinitionIsSkipped() throws Exception
    {
        assertEquals(Arrays.asList("A"), new ArrayList<>(VCFFieldDefinitionParser.parse(Arrays.asList(null, "<ID=A,Number=1>"))
                                                                                 .keySet()));
    }

    @Test
    public void testLaterDefinitionOfTheSameIdWinsAndKeepsTheFirstPosition() throws Exception
    {
        Map<String, VCFFieldDefinition> definitions = parse("<ID=Q5,Number=1,Type=String,Description=\"first\">",
                                                            "<ID=Q9,Number=1,Type=String,Description=\"between\">",
                                                            "<ID=Q5,Number=2,Type=Integer,Description=\"second\">");
        assertEquals(Arrays.asList("Q5", "Q9"), new ArrayList<>(definitions.keySet()));
        assertEquals("second", definitions.get("Q5")
                                          .getDescription());
        assertEquals("2", definitions.get("Q5")
                                     .getNumber());
        assertEquals("Integer", definitions.get("Q5")
                                           .getType());
    }

    @Test
    public void testQuotedValueMayHoldCommasAnglesAndEqualsSigns() throws Exception
    {
        assertEquals("has > angle and = sign, and comma", description("<ID=Q,Number=1,Type=String,Description=\"has > angle and = sign, and comma\">"));
    }

    @Test
    public void testEscapedQuoteIsAQuote() throws Exception
    {
        assertEquals("A \"quoted\" word, with comma", description("<ID=Q,Number=1,Type=String,Description=\"A \\\"quoted\\\" word, with comma\">"));
    }

    @Test
    public void testEscapedBackslashIsABackslash() throws Exception
    {
        assertEquals("back\\slash", description("<ID=Q,Number=1,Type=String,Description=\"back\\\\slash\">"));
    }

    @Test
    public void testEscapesAreReadInASinglePass() throws Exception
    {
        assertEquals("ends with a backslash\\", description("<ID=Q,Number=1,Type=String,Description=\"ends with a backslash\\\\\">"));
        assertEquals("\\\" is an escaped backslash and a quote", description("<ID=Q,Number=1,Type=String,Description=\"\\\\\\\" is an escaped backslash and a quote\">"));
    }

    @Test
    public void testOtherBackslashesStayAsTheyAre() throws Exception
    {
        assertEquals("line\\nbreak and \\t tab and \\x", description("<ID=Q,Number=1,Type=String,Description=\"line\\nbreak and \\t tab and \\x\">"));
    }

    @Test
    public void testUnquotedValueIsNotUnescaped() throws Exception
    {
        assertEquals("a\\\\b", description("<ID=Q,Number=1,Type=String,Description=a\\\\b>"));
    }

    @Test
    public void testSpacesAfterCommasAreTolerated() throws Exception
    {
        VCFFieldDefinition definition = parse("<ID=Q, Number=., Type=Integer, Description=\"spaces after commas\">").get("Q");
        assertEquals(".", definition.getNumber());
        assertEquals("Integer", definition.getType());
        assertEquals("spaces after commas", definition.getDescription());
    }

    /** the keys of the attributes take underscores, dots and hyphens too, like the keys of the header lines the definitions come from */
    @Test
    public void testAttributeKeysWithUnderscoreDotAndHyphenDoNotHideTheOthers() throws Exception
    {
        VCFFieldDefinition definition = parse("<ID=my_id.x-1,Source_x.y-z=\"a=b\",Number=1,Type=Integer,Extra-key=7,Description=\"d\">").get("my_id.x-1");

        assertEquals("my_id.x-1", definition.getId());
        assertEquals("1", definition.getNumber());
        assertEquals("Integer", definition.getType());
        assertEquals("d", definition.getDescription());
    }
}
