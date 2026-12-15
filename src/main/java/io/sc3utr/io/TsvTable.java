// SPDX-License-Identifier: GPL-3.0-only
// Copyright (C) 2026 George Boateng-Sarfo
// sc3UTR single-cell engine, integrated into APAURA; see NOTICE.md.
package io.sc3utr.io;

import java.io.*;
import java.nio.file.*;
import java.util.*;

public final class TsvTable {
    private final List<String> header;
    private final Map<String, Integer> index;
    private final List<String[]> rows;

    private TsvTable(List<String> header, List<String[]> rows) {
        this.header = header;
        this.rows = rows;
        this.index = new LinkedHashMap<>();
        for (int i = 0; i < header.size(); i++) index.put(header.get(i), i);
    }

    public static TsvTable read(Path path) throws IOException {
        try (BufferedReader br = Files.newBufferedReader(path)) {
            String line;
            do {
                line = br.readLine();
                if (line == null) throw new IllegalArgumentException("Empty TSV: " + path);
            } while (line.trim().isEmpty() || line.startsWith("#"));

            String[] h = line.split("\\t", -1);
            List<String> header = Arrays.asList(h);
            List<String[]> rows = new ArrayList<>();
            while ((line = br.readLine()) != null) {
                if (line.trim().isEmpty() || line.startsWith("#")) continue;
                String[] fields = line.split("\\t", -1);
                if (fields.length != h.length) {
                    throw new IllegalArgumentException("Wrong number of columns in " + path + ": " + line);
                }
                rows.add(fields);
            }
            return new TsvTable(header, rows);
        }
    }

    public boolean hasColumn(String name) { return index.containsKey(name); }

    public void requireColumns(String... names) {
        for (String n : names) {
            if (!hasColumn(n)) throw new IllegalArgumentException("Missing required column '" + n + "'. Available: " + header);
        }
    }

    public String get(String[] row, String column) {
        Integer i = index.get(column);
        if (i == null) throw new IllegalArgumentException("Unknown column: " + column);
        return row[i];
    }

    public List<String[]> rows() { return rows; }
    public List<String> header() { return header; }
}
