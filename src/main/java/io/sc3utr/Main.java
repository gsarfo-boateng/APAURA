// SPDX-License-Identifier: GPL-3.0-only
// Copyright (C) 2026 George Boateng-Sarfo
// sc3UTR single-cell engine, integrated into APAURA; see NOTICE.md.
package io.sc3utr;
import io.sc3utr.cli.*;
import java.util.*;
public final class Main {
    public static final String VERSION="0.9.4-java8+apaura";
    public static void main(String[] args){
        try { run(args); }
        catch(IllegalArgumentException e){System.err.println("ERROR: "+e.getMessage());System.exit(2);}
        catch(Exception e){e.printStackTrace();System.exit(1);}
    }
    public static void run(String[] args) throws Exception {
        if(args.length==0||args[0].equals("--help")||args[0].equals("help")){help();return;}
        if(args[0].equals("--version")||args[0].equals("version")){System.out.println("sc3UTR "+VERSION);return;}
        String[] r=Arrays.copyOfRange(args,1,args.length);
        String cmd=args[0].toLowerCase(Locale.ROOT);
        if(cmd.equals("compare"))new CompareCommand().run(r);
        else if(cmd.equals("reference"))new ReferenceCommand().run(r);
        else if(cmd.equals("gtf-sites")||cmd.equals("gff-sites"))new GtfSitesCommand().run(r);
        else if(cmd.equals("import-sites"))new ImportSitesCommand().run(r);
        else if(cmd.equals("merge-sites"))new MergeSitesCommand().run(r);
        else if(cmd.equals("quantify"))new QuantifyCommand().run(r);
        else throw new IllegalArgumentException("Unknown command: "+args[0]);
    }
    private static void help(){System.out.println("sc3UTR "+VERSION+" commands: gtf-sites, import-sites, merge-sites, quantify, reference, compare");}
}
