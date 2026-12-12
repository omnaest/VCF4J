package org.omnaest.genomics.vcf.domain;

import java.util.Comparator;
import java.util.Optional;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Stream;

/**
 * Version of the variant call format, as named by the ##fileformat line.<br>
 * <br>
 * This is the one place which knows the versions the library reads: their fileformat token, their major and minor number, whether their values are percent
 * encoded, and which version's rules apply to the fileformat text of a file ({@link #resolve(String)}). The parsers, the version detection and the percent
 * decoding are all keyed by it.<br>
 * <br>
 * Versions compare by their integer major and minor number, never as a decimal number: VCFv4.10 is newer than VCFv4.4 and is not VCFv4.1.
 *
 * @see #resolve(String)
 */
public enum VCFVersion
{
    V4_1(4, 1, false), V4_2(4, 2, false), V4_3(4, 3, true), V4_4(4, 4, true);

    private static final Pattern FILE_FORMAT = Pattern.compile("^VCFv(\\d+)\\.(\\d+)$", Pattern.CASE_INSENSITIVE);

    private final int            major;
    private final int            minor;
    private final boolean        percentEncoded;

    private VCFVersion(int major, int minor, boolean percentEncoded)
    {
        this.major = major;
        this.minor = minor;
        this.percentEncoded = percentEncoded;
    }

    /**
     * Returns the value of the ##fileformat line of this version, e.g. "VCFv4.3"
     *
     * @return
     */
    public String getFileFormat()
    {
        return "VCFv" + this.major + "." + this.minor;
    }

    /**
     * Returns the integer major number, which is 4 for all known versions
     *
     * @return
     */
    public int getMajor()
    {
        return this.major;
    }

    /**
     * Returns the integer minor number, e.g. 3 for VCFv4.3
     *
     * @return
     */
    public int getMinor()
    {
        return this.minor;
    }

    /**
     * Returns true, if values of this version may hold percent encoded characters (%3A, %3B, %3D, %25, %2C, %0D, %0A and %09), which is the case since VCF 4.3
     *
     * @return
     */
    public boolean isPercentEncoded()
    {
        return this.percentEncoded;
    }

    /**
     * Returns the version whose rules apply to a file with the given ##fileformat value:
     * <ul>
     * <li>The version itself, if the value names a known version.</li>
     * <li>The oldest known version, if the value names an older VCF 4.x, like VCFv4.0.</li>
     * <li>The newest known version, if the value names a newer VCF 4.x, like VCFv4.5 or VCFv4.10. Its rules apply including its percent decoding.</li>
     * <li>The newest known version below the value, if the value falls between two known versions.</li>
     * <li>{@link Optional#empty()} for anything else: another major version like VCFv5.0 or VCFv3.3, text that is no fileformat value, null and blank.</li>
     * </ul>
     * The value is matched ignoring case and surrounding whitespace, and the minor number is compared as an integer.
     *
     * @param fileFormat
     *            the ##fileformat value like "VCFv4.2", not the whole line
     * @return
     */
    public static Optional<VCFVersion> resolve(String fileFormat)
    {
        if (fileFormat == null)
        {
            return Optional.empty();
        }
        Matcher matcher = FILE_FORMAT.matcher(fileFormat.strip());
        if (!matcher.matches())
        {
            return Optional.empty();
        }

        int major = toInt(matcher.group(1));
        int minor = toInt(matcher.group(2));
        Comparator<VCFVersion> byMinor = Comparator.comparingInt(version -> version.minor);

        return Optional.ofNullable(versionsOfMajor(major).filter(version -> version.minor <= minor)
                                                         .max(byMinor)
                                                         .orElseGet(() -> versionsOfMajor(major).min(byMinor)
                                                                                                .orElse(null)));
    }

    private static Stream<VCFVersion> versionsOfMajor(int major)
    {
        return Stream.of(values())
                     .filter(version -> version.major == major);
    }

    /** a digit sequence beyond the integer range is larger than any known number */
    private static int toInt(String digits)
    {
        try
        {
            return Integer.parseInt(digits);
        }
        catch (NumberFormatException e)
        {
            return Integer.MAX_VALUE;
        }
    }
}
