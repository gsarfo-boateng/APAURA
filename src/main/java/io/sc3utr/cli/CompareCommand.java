// SPDX-License-Identifier: GPL-3.0-only
// Copyright (C) 2026 George Boateng-Sarfo
// sc3UTR single-cell engine, integrated into APAURA; see NOTICE.md.
package io.sc3utr.cli;
import io.sc3utr.analysis.*;import io.sc3utr.io.*;import io.sc3utr.model.*;import java.nio.file.*;import java.util.*;
public final class CompareCommand{
 public void run(String[]argv)throws Exception{Args a=new Args(argv);if(a.has("--help")){help();return;}Path sp=Paths.get(a.require("--sites")),samp=Paths.get(a.require("--samples")),cp=Paths.get(a.require("--counts")),out=Paths.get(a.require("--out")),cells=a.has("--cells")?Paths.get(a.require("--cells")):null;String control=a.require("--control"),treated=a.require("--treated"),groupBy=a.has("--group-by")?a.require("--group-by"):a.get("--group-column","cell_type");GroupingSpec grouping=new GroupingSpec(groupBy,a.get("--group-separator","::"),a.has("--label-group-columns"));long minSample=a.getInt("--min-sample-count",5),minCondition=a.getInt("--min-condition-count",20);double minDelta=a.getDouble("--min-delta",0.10),minJsd=a.getDouble("--min-jsd",0.10),fdr=a.getDouble("--fdr",0.05),minInter=a.getDouble("--min-interaction",0.10);int perms=a.getInt("--distribution-permutations",9999);
  String geneTest=a.has("--gene-test")?a.require("--gene-test"):"js-permutation";
  if(!"js-permutation".equals(geneTest)&&!"ql-dm".equals(geneTest))throw new IllegalArgumentException("sc compare --gene-test must be js-permutation or ql-dm");
  boolean quasi="ql-dm".equals(geneTest);
  if(quasi)System.err.println("[APAURA] WARNING: experimental sample-pseudobulk QL-DM; calibration of this single-cell extension is not established. Biological samples, not cells, are replicates.");
  Map<String,PolyASite>sites=InputLoader.loadSites(sp);Map<String,GeneSites>genes=InputLoader.buildGenes(sites.values());Map<String,SampleInfo>samples=InputLoader.loadSamples(samp);InputLoader.validateConditions(samples,control,treated);Map<ComparisonEngine.Key,Map<String,Long>>counts=InputLoader.loadCounts(cp,sites,cells,grouping);List<Result>rs=new ComparisonEngine(genes,counts,samples,control,treated,minSample,minCondition,minDelta,minJsd,fdr,perms,quasi).run();Files.createDirectories(out);ResultWriter.writeAll(out,rs);List<InteractionResult>ints=Collections.emptyList();if(!a.has("--no-interactions")){ints=new InteractionEngine(genes,counts,samples,control,treated,minSample,minInter,minDelta,fdr).run();InteractionWriter.write(out.resolve("condition_x_group_interactions.tsv"),ints);}UnifiedWriter.writeDifferential(out.resolve("unified_results.tsv"),rs,ints,control,treated);long sig=ints.stream().filter(r->Double.isFinite(r.qvalue)&&r.qvalue<=fdr&&Math.abs(r.interactionEffect)>=minInter).count();System.out.printf(Locale.ROOT,"sc3UTR compare complete.%nGrouping hierarchy: %s%nGroups: %d%nResults: %d%nCondition x group contrasts: %d formal calls of %d reported (Welch diagnostic only)%nUnified output: %s%n",grouping.displayName(),counts.keySet().stream().map(ComparisonEngine.Key::group).distinct().count(),rs.size(),sig,ints.size(),out.resolve("unified_results.tsv").toAbsolutePath());}
 private static void help(){System.out.println("sc3utr compare\n" +
"Required: --sites FILE --samples FILE --counts FILE --control NAME --treated NAME --out DIR\n" +
"Cell counts: --cells FILE --group-by cell_type,cell_subtype [or legacy --group-column]\n" +
"Options: --group-separator :: --label-group-columns --min-sample-count 5 --min-condition-count 20\n" +
"         --min-delta 0.10 --min-jsd 0.10 --fdr 0.05 --distribution-permutations 9999\n" +
"         --gene-test js-permutation|ql-dm [js-permutation; ql-dm experimental]\n" +
"         --min-interaction 0.10 --no-interactions\n" +
"Interaction = [treated(group1-group2)] - [control(group1-group2)] using biological-sample paired group contrasts.");}
}