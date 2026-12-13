package org.apaura.analysis;

import org.apaura.model.EndKey;
import org.apaura.model.Sample;
import org.apaura.model.Strand;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileInputStream;
import java.io.FileNotFoundException;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.List;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;
import java.util.zip.GZIPInputStream;

/** Extracts transcript-oriented 3' ends from IsoQuant corrected-read BED output. */
public final class IsoQuantEndExtractor {

    private IsoQuantEndExtractor() {
        // Utility class.
    }

    public static Map<EndKey, Integer> extract(String path, String strandMode)
            throws IOException {
        EndExtractor.validateStrandMode(strandMode);
        File correctedBed = findCorrectedBed(new File(path));
        if (correctedBed == null) {
            throw new FileNotFoundException(
                    "Could not find *corrected_reads.bed or *.bed.gz under " + path
            );
        }

        Map<EndKey, Integer> counts = new HashMap<EndKey, Integer>();
        Set<String> seenReadIds = new HashSet<String>();
        long rows = 0;
        long endsRetained = 0;

        try (BufferedReader reader = open(correctedBed)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.trim().isEmpty() || line.startsWith("#")) {
                    continue;
                }

                String[] fields = line.split("\t");
                if (fields.length < 3) {
                    continue;
                }

                Integer start0 = parseInt(fields[1]);
                Integer end0 = parseInt(fields[2]);
                if (start0 == null || end0 == null) {
                    continue;
                }
                rows++;

                String readId = fields.length > 3 ? fields[3] : null;
                if (readId != null && !readId.isEmpty() && !seenReadIds.add(readId)) {
                    continue;
                }

                Strand strand = fields.length > 5
                        ? Strand.parse(fields[5])
                        : Strand.UNKNOWN;
                strand = applyStrandMode(strand, strandMode);

                if (strand == Strand.UNKNOWN) {
                    throw new IOException(
                            "IsoQuant corrected BED lacks usable strand in column 6: "
                                    + correctedBed
                                    + ". Use --strand-mode plus/minus only if biologically justified."
                    );
                }

                int position0 = strand == Strand.MINUS ? start0 : end0 - 1;
                if (position0 < 0) {
                    continue;
                }

                EndKey end = new EndKey(fields[0], position0, strand);
                Integer previous = counts.get(end);
                counts.put(end, (previous == null ? 0 : previous) + 1);
                endsRetained++;
            }
        }

        System.err.println(
                "[APAURA] IsoQuant " + correctedBed.getCanonicalPath()
                        + ": rows=" + rows
                        + " retained_3p_ends=" + endsRetained
                        + " unique_positions=" + counts.size()
        );
        return counts;
    }

    private static BufferedReader open(File file) throws IOException {
        InputStream input = new FileInputStream(file);
        if (file.getName().endsWith(".gz")) {
            input = new GZIPInputStream(input);
        }
        return new BufferedReader(new InputStreamReader(input, StandardCharsets.UTF_8));
    }

    private static Strand applyStrandMode(Strand strand, String strandMode) {
        if ("flip".equalsIgnoreCase(strandMode)) {
            return strand.flip();
        }
        if ("plus".equalsIgnoreCase(strandMode)) {
            return Strand.PLUS;
        }
        if ("minus".equalsIgnoreCase(strandMode)) {
            return Strand.MINUS;
        }
        return strand;
    }

    private static Integer parseInt(String value) {
        try {
            return Integer.valueOf(value);
        } catch (NumberFormatException exception) {
            return null;
        }
    }

    // Resolve every sample before counting any reads; reject aliases of one file.
    public static List<Sample> resolveSamples(List<Sample> samples) throws IOException {
        List<Sample> resolved = new ArrayList<Sample>();
        List<File> seen = new ArrayList<File>();
        for (Sample sample : samples) {
            File bed = findCorrectedBed(new File(sample.path));
            if (bed == null) {
                throw new FileNotFoundException("Missing corrected BED for sample "
                        + sample.name + ": " + sample.path);
            }
            for (File prior : seen) {
                if (bed.equals(prior) || java.nio.file.Files.isSameFile(bed.toPath(), prior.toPath())) {
                    throw new IOException("Duplicate resolved IsoQuant input for sample "
                            + sample.name + ": " + bed);
                }
            }
            seen.add(bed);
            resolved.add(new Sample(sample.name, sample.condition, bed.getCanonicalPath()));
            System.err.println("[APAURA] IsoQuant sample " + sample.name + " -> " + bed);
        }
        return resolved;
    }

    private static File findCorrectedBed(File path) throws IOException {
        if (path.isFile()) {
            return isAppleDouble(path) ? null : path.getCanonicalFile();
        }
        List<File> matches = new ArrayList<File>();
        collectCorrectedBeds(path, matches, new HashSet<String>());
        if (matches.size() > 1) {
            throw new IOException("Ambiguous IsoQuant input " + path
                    + ": found multiple corrected_reads BED files " + matches
                    + ". Supply the exact sample-specific BED path.");
        }
        return matches.isEmpty() ? null : matches.get(0);
    }

    private static void collectCorrectedBeds(File path, List<File> matches,
            Set<String> visited) throws IOException {
        if (!path.isDirectory() || !visited.add(path.getCanonicalPath())) {
            return;
        }
        File[] children = path.listFiles();
        if (children == null) {
            throw new IOException("Cannot list IsoQuant directory: " + path);
        }
        Arrays.sort(children, Comparator.comparing(File::getName));
        for (File child : children) {
            if (isAppleDouble(child)) {
                continue;
            }
            String name = child.getName();
            if (child.isFile() && (name.endsWith("corrected_reads.bed")
                    || name.endsWith("corrected_reads.bed.gz"))) {
                File canonical = child.getCanonicalFile();
                if (!matches.contains(canonical)) {
                    matches.add(canonical);
                }
            } else if (child.isDirectory()) {
                collectCorrectedBeds(child, matches, visited);
            }
        }
    }

    private static boolean isAppleDouble(File file) {
        return file.getName().startsWith("._");
    }
}
