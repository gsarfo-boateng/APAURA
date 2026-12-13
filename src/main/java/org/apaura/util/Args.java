package org.apaura.util;

import java.util.ArrayList;
import java.util.Collections;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

public final class Args {
    private final Map<String, String> values = new LinkedHashMap<String, String>();
    private final Set<String> flags = new HashSet<String>();
    private final List<String> positional = new ArrayList<String>();
    private final Set<String> seen = new HashSet<String>();
    private final Set<String> duplicates = new java.util.LinkedHashSet<String>();

    public Args(String[] args, int start) {
        for (int i = start; i < args.length; i++) {
            String a = args[i];
            if (a.startsWith("--")) {
                String key = a.substring(2);
                int eq = key.indexOf('=');
                String option = eq >= 0 ? key.substring(0, eq) : key;
                if (!seen.add(option)) duplicates.add(option);
                if (eq >= 0) {
                    values.put(key.substring(0, eq), key.substring(eq + 1));
                } else if (i + 1 < args.length && !args[i + 1].startsWith("--")) {
                    values.put(key, args[++i]);
                } else {
                    flags.add(key);
                }
            } else {
                positional.add(a);
            }
        }
    }

    /** Validate the command's option names and value/flag arity before analysis. */
    public void validate(String command, String valueNames, String flagNames) {
        Set<String> allowedValues = names(valueNames);
        Set<String> allowedFlags = names(flagNames);
        if (!duplicates.isEmpty()) {
            throw new IllegalArgumentException("Duplicate option --" + duplicates.iterator().next());
        }
        if (!positional.isEmpty()) {
            throw new IllegalArgumentException("Unexpected positional argument: " + positional.get(0));
        }
        Set<String> keys = new java.util.TreeSet<String>();
        keys.addAll(values.keySet()); keys.addAll(flags);
        for (String key : keys) {
            if (!allowedValues.contains(key) && !allowedFlags.contains(key)) {
                throw new IllegalArgumentException("Unknown option --" + key + " for " + command);
            }
            if (allowedValues.contains(key)) {
                if (!values.containsKey(key)) throw new IllegalArgumentException("Missing value for --" + key);
                if (values.get(key).trim().isEmpty()) throw new IllegalArgumentException("Empty value for --" + key);
            } else if (values.containsKey(key)) {
                String value = values.get(key);
                if (!"true".equalsIgnoreCase(value) && !"false".equalsIgnoreCase(value)) {
                    throw new IllegalArgumentException("Expected true or false for --" + key);
                }
            }
        }
    }

    private static Set<String> names(String list) {
        Set<String> out = new HashSet<String>();
        if (!list.isEmpty()) Collections.addAll(out, list.split(" "));
        return out;
    }

    public boolean has(String key) {
        return values.containsKey(key) || flags.contains(key);
    }

    public String get(String key, String def) {
        return values.containsKey(key) ? values.get(key) : def;
    }

    public String require(String key) {
        String v = values.get(key);
        if (v == null || v.isEmpty()) throw new IllegalArgumentException("Missing required option --" + key);
        return v;
    }

    public int getInt(String key, int def) {
        return Integer.parseInt(get(key, Integer.toString(def)));
    }

    public double getDouble(String key, double def) {
        double value = Double.parseDouble(get(key, Double.toString(def)));
        if (!Double.isFinite(value)) throw new IllegalArgumentException("Expected finite number for --" + key);
        return value;
    }

    public boolean flag(String key) {
        return flags.contains(key) || "true".equalsIgnoreCase(values.get(key));
    }

    public List<String> positional() {
        return Collections.unmodifiableList(positional);
    }
}