// Standalone validation driver. Uses APAURA's unchanged statistical classes.
import java.io.*;
import java.nio.file.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.apaura.stats.ModeratedDirichletMultinomial;
import org.apaura.stats.QuasiDirichletMultinomial;
import org.apaura.stats.MultipleTesting;

public final class CLLCalibration {
    static final String[] FAMILIES={"TUTR","ALE","IPA","gene"};
    static final String[] MODELS={"moderated-dm","ql-dm"};
    static final long SEED=2026122001L;
    static int minEvidence=10, minRep=3, N;
    static List<String> samples=new ArrayList<>(), conditions=new ArrayList<>();
    static Map<String,Integer> sampleIndex=new LinkedHashMap<>();
    static List<Event> events=new ArrayList<>();
    static List<Gene> genes=new ArrayList<>();
    static Map<String,Gene> geneMap=new LinkedHashMap<>();
    static Map<String,Event> eventMap=new LinkedHashMap<>();

    static void require(boolean b,String msg) { if(!b) throw new IllegalArgumentException(msg); }
    static class TSV implements AutoCloseable {
        BufferedReader r; Map<String,Integer> idx=new HashMap<>(); String[] v;
        TSV(Path p)throws IOException{
            r=Files.newBufferedReader(p,StandardCharsets.UTF_8);
            String header=r.readLine(); require(header!=null,"Missing header: "+p);
            String[] a=header.split("\t",-1);
            for(int i=0;i<a.length;i++) require(idx.put(a[i],i)==null,"Duplicate column "+a[i]);
        }
        boolean next()throws IOException{String l=r.readLine(); if(l==null)return false; v=l.split("\t",-1); require(v.length==idx.size(),"Malformed TSV row: "+l);return true;}
        String s(String col){Integer i=idx.get(col);require(i!=null,"Missing column "+col);return v[i];}
        int i(String col){return Integer.parseInt(s(col));}
        double d(String col){String x=s(col);return x.equals("NA")||x.isEmpty()?Double.NaN:Double.parseDouble(x);}
        public void close()throws IOException{r.close();}
    }
    static class Gene {
        final String id; final int planned;
        List<Event> events=new ArrayList<>();
        Gene(String id,int planned){this.id=id;this.planned=planned;}
    }
    static class Event {
        String id,family; Gene gene; int[] evidence; int[][] counts;
        TreeMap<Integer,int[]> features=new TreeMap<>();
        Event(String f,String id,Gene g){family=f;this.id=id;gene=g;evidence=new int[N];Arrays.fill(evidence,-1);}
        String key(){return family+":"+id;}
        void add(int sample,int rank,int count,int depth){
            require(count>=0&&depth>=0,"Negative count "+key());
            require(evidence[sample]<0||evidence[sample]==depth,"Inconsistent evidence "+key());
            evidence[sample]=depth;
            int[] cells=features.computeIfAbsent(rank,k->{int[] a=new int[N];Arrays.fill(a,-1);return a;});
            require(cells[sample]==-1,"Duplicate count row "+key()+" "+sample);
            cells[sample]=count;
        }
        void finish(){
            require(features.size()>=2,"Fewer than 2 features "+key());
            counts=new int[N][features.size()]; int j=0;
            for(int[] a:features.values()){
                for(int i=0;i<N;i++){require(a[i]>=0,"Missing count "+key());counts[i][j]=a[i];}
                j++;
            }
            for(int i=0;i<N;i++) require(evidence[i]>=0,"Missing sample "+key());
            features=null;
        }
    }
    static Event getEvent(String f,String id,String gene){
        // Native events can be emitted even when the architecture-filtered gene
        // summary does not contain their gene. Preserve them for event fitting/BH.
        // A sentinel planned=-1 excludes only the gene-level omnibus.
        Gene g=geneMap.computeIfAbsent(gene,k->new Gene(k,-1));
        String key=f+":"+id;
        Event e=eventMap.get(key);
        if(e==null){e=new Event(f,id,g);eventMap.put(key,e);events.add(e);g.events.add(e);}
        require(e.gene==g,"Conflicting gene ID "+key);
        return e;
    }
    static void read(Path sampleSheet,Path details)throws IOException{
        try(TSV t=new TSV(sampleSheet)){
            String col=t.idx.containsKey("sample")?"sample":"sample_id";
            while(t.next()){
                String s=t.s(col);require(sampleIndex.put(s,samples.size())==null,"Duplicate sample "+s);
                samples.add(s);conditions.add(t.s("condition"));
            }
        }
        N=samples.size(); require(N>0,"No samples");
        try(TSV t=new TSV(details.resolve("gene_statistics.tsv"))){
            while(t.next()){Gene g=new Gene(t.s("gene_id"),t.i("planned_events"));require(geneMap.put(g.id,g)==null,"Duplicate gene "+g.id);genes.add(g);}
        }
        for(String family:Arrays.copyOf(FAMILIES,3)){
            String file=family.equals("TUTR")?"pau.tsv":family.equals("ALE")?"ale_usage.tsv":"ipa_usage.tsv";
            try(TSV t=new TSV(details.resolve(file))){
                while(t.next()){
                    Integer s=sampleIndex.get(t.s("sample"));require(s!=null,"Unexpected sample");
                    require(t.s("condition").equals(conditions.get(s)),"Condition mismatch");
                    String g=t.s("gene_id");
                    if(family.equals("TUTR"))getEvent(family,t.s("group_id"),g).add(s,t.i("site_rank"),t.i("pseudo_count"),t.i("total_evidence_reads"));
                    else if(family.equals("ALE"))getEvent(family,g+"|ALE",g).add(s,t.i("branch_rank"),t.i("branch_reads"),t.i("total_branch_evidence"));
                    else {
                        Event e=getEvent(family,t.s("ipa_id"),g);
                        e.add(s,1,t.i("ipa_specific_reads"),t.i("total_evidence_reads"));
                        e.add(s,2,t.i("continuation_reads"),t.i("total_evidence_reads"));
                    }
                }
            }
        }
        for(Event e:events)e.finish();
        for(Gene g:genes)require(g.planned==g.events.size(),"Planned-event count mismatch "+g.id+" "+g.planned+" vs "+g.events.size());
        System.out.println("Loaded "+N+" samples, "+genes.size()+" emitted genes, "+
                (geneMap.size()-genes.size())+" event-only genes, "+events.size()+" native events.");
    }
    static class Observation {
        int[] donors, labels;
        Event injected;
        int from,to;
        Observation(int[] donors,int[] labels){this.donors=donors;this.labels=labels;}
    }
    static class Design {
        String type,label; int batch;
        List<Gene> genes;
        Map<Gene,Observation> obs;
        Design(String t,String l,int b,List<Gene> g,Map<Gene,Observation> o){type=t;label=l;batch=b;genes=g;obs=o;}
        boolean truth(Event e){return obs.get(e.gene).injected==e;}
        boolean truth(Gene g){return obs.get(g).injected!=null;}
    }
    static Design shared(String type,String label,int batch,int[] donors,int[] labels){
        Observation o=new Observation(donors,labels);
        Map<Gene,Observation> m=new HashMap<>();for(Gene g:geneMap.values())m.put(g,o);
        return new Design(type,label,batch,genes,m);
    }
    static class Result {
        Map<String,Double> p=new HashMap<>(), q=new HashMap<>();
        Map<String,Integer> testedEvents=new HashMap<>();
    }
    static double val(Map<String,Double> m,String key){return m.getOrDefault(key,Double.NaN);}
    static int total(int[] a){int n=0;for(int x:a)n=Math.addExact(n,x);return n;}
    static int[] altered(Event e,Observation o,int j){
        int[] a=e.counts[o.donors[j]];
        if(o.injected!=e||o.labels[j]!=1)return a;
        int[] b=a.clone();int move=Math.min(b[o.from],(int)Math.round(.20*total(b)));
        b[o.from]-=move;b[o.to]+=move;return b;
    }
    static Result fit(Design d,String model){
        Result result=new Result();
        Set<Gene> included=d.obs.keySet();
        for(String family:Arrays.copyOf(FAMILIES,3)){
            List<ModeratedDirichletMultinomial.Event> data=new ArrayList<>();
            List<Event> familyEvents=new ArrayList<>();
            // Preserve the original input order and native event IDs for prior training.
            for(Event e:events){
                if(!e.family.equals(family)||!included.contains(e.gene))continue;
                familyEvents.add(e);Observation o=d.obs.get(e.gene);
                List<int[]> counts=new ArrayList<>();List<Integer> labels=new ArrayList<>();
                int[] n={0,0};
                for(int j=0;j<o.donors.length;j++){
                    if(e.evidence[o.donors[j]]<minEvidence)continue;
                    counts.add(altered(e,o,j));labels.add(o.labels[j]);n[o.labels[j]]++;
                }
                if(n[0]<minRep||n[1]<minRep)continue;
                int[] labelArray=labels.stream().mapToInt(Integer::intValue).toArray();
                data.add(new ModeratedDirichletMultinomial.Event(e.id,counts.toArray(new int[0][]),labelArray));
            }
            if(model.equals("moderated-dm")){
                for(ModeratedDirichletMultinomial.Result r:ModeratedDirichletMultinomial.test(data).results)
                    if(r.converged&&Double.isFinite(r.pvalue))result.p.put(family+":"+r.id,r.pvalue);
            }else{
                for(QuasiDirichletMultinomial.Result r:QuasiDirichletMultinomial.test(data,QuasiDirichletMultinomial.Working.COMMON).results)
                    if(r.converged&&Double.isFinite(r.pvalue))result.p.put(family+":"+r.id,r.pvalue);
            }
            double[] pp=new double[familyEvents.size()];
            for(int i=0;i<pp.length;i++)pp[i]=val(result.p,familyEvents.get(i).key());
            double[] qq=MultipleTesting.bh(pp);
            for(int i=0;i<qq.length;i++)result.q.put(familyEvents.get(i).key(),qq[i]);
        }
        double[] gp=new double[d.genes.size()];
        for(int i=0;i<gp.length;i++){
            Gene g=d.genes.get(i);double best=Double.POSITIVE_INFINITY;int tested=0;
            for(Event e:g.events){double p=val(result.p,e.key());if(Double.isFinite(p)){best=Math.min(best,p);tested++;}}
            result.testedEvents.put(g.id,tested);
            gp[i]=tested==0?1.0:Math.min(1.0,g.planned*best);
            if(tested>0)result.p.put("gene:"+g.id,gp[i]);
        }
        double[] gq=MultipleTesting.bh(gp);
        for(int i=0;i<gq.length;i++){Gene g=d.genes.get(i);if(result.testedEvents.get(g.id)>0)result.q.put("gene:"+g.id,gq[i]);}
        return result;
    }
    static boolean close(double a,double b){
        if(Double.isNaN(a)||Double.isNaN(b))return Double.isNaN(a)&&Double.isNaN(b);
        return Math.abs(a-b)<=Math.max(1e-12,5e-5*Math.max(Math.abs(a),Math.abs(b)));
    }
    static void verify(Path details, String model, Result r, PrintWriter out)throws IOException{
        for(String scope:new String[]{"event","gene"}){
            int records=0,tested=0,called=0,bad=0;Set<String> seen=new HashSet<>();
            Path path=details.resolve(scope.equals("event")?"apa_events_full.tsv":"gene_statistics.tsv");
            try(TSV t=new TSV(path)){
                while(t.next()){
                    String key=scope.equals("event")?t.s("event_type")+":"+t.s("event_id"):"gene:"+t.s("gene_id");
                    require(seen.add(key),"Duplicate native result "+key);
                    Gene nativeGene=scope.equals("gene")?geneMap.get(t.s("gene_id")):null;
                    require(scope.equals("event")?eventMap.containsKey(key):(nativeGene!=null&&nativeGene.planned>=0),"Unknown native result "+key);
                    if(scope.equals("event"))require(eventMap.get(key).gene.id.equals(t.s("gene_id")),"Native event/gene mismatch "+key);
                    else require(nativeGene.planned==t.i("planned_events"),"Native planned-event factor mismatch "+key);
                    double p=t.d("pvalue"),q=t.d("fdr"),a=val(r.p,key),b=val(r.q,key);
                    records++;if(Double.isFinite(p))tested++;if(q<=.05)called++;
                    boolean countOK=scope.equals("event")||r.testedEvents.get(t.s("gene_id"))==t.i("tested_events");
                    if(!close(a,p)||!close(b,q)||(b<=.05)!=(q<=.05)||!countOK){
                        bad++;if(bad<=15)System.err.println(model+" "+key+" native "+p+" "+q+" replay "+a+" "+b);
                    }
                }
            }
            require(seen.size()==(scope.equals("event")?events.size():genes.size()),"Native row count mismatch "+scope);
            out.println(model+"\t"+scope+"\t"+records+"\t"+tested+"\t"+called+"\t"+bad);out.flush();
            require(bad==0,"Replay mismatch: STOP before simulation or splitting ("+model+" "+scope+" "+bad+" rows)");
            System.out.println("PASS native replay "+model+" "+scope+" records="+records+" tested="+tested+" calls="+called);
        }
    }
    static void row(PrintWriter w,Object... a){for(int i=0;i<a.length;i++){if(i>0)w.print('\t');w.print(a[i]);}w.println();w.flush();}
    static class Metrics{
        int records,alts,tests,altTested,nullTested,rawFalse,rawTrue,called,altCalls,nullCalls;
        void count(boolean a,double p,double q){
            records++;if(a)alts++;
            if(Double.isFinite(p)){tests++;if(a)altTested++;else nullTested++;if(p<=.05){if(a)rawTrue++;else rawFalse++;}}
            if(q<=.05){called++;if(a)altCalls++;else nullCalls++;}
        }
        double fdp(){return called==0?0.0:nullCalls/(double)called;}
        double power(){return alts==0?Double.NaN:altCalls/(double)alts;}
        double fpr(){return nullTested==0?Double.NaN:rawFalse/(double)nullTested;}
    }
    static class Summary {
        int n,any;
        double fdp,fdp2,fpr,power,calls;int nfpr,npower;
        void add(Metrics m){n++;fdp+=m.fdp();fdp2+=m.fdp()*m.fdp();calls+=m.called;if(m.called>0)any++;if(Double.isFinite(m.fpr())){fpr+=m.fpr();nfpr++;}if(Double.isFinite(m.power())){power+=m.power();npower++;}}
    }
    static Map<String,Summary> summaries=new TreeMap<>();
    static String fmt(double x){return Double.isFinite(x)?String.format(Locale.ROOT,"%.8g",x):"NA";}
    static void report(Design d,String model,Result r,PrintWriter w){
        Map<String,Metrics> ms=new LinkedHashMap<>();for(String f:FAMILIES)ms.put(f,new Metrics());
        for(Gene g:d.genes){
            String k="gene:"+g.id;ms.get("gene").count(d.truth(g),val(r.p,k),val(r.q,k));
        }
        for(Event e:events)if(d.obs.containsKey(e.gene))
            ms.get(e.family).count(d.truth(e),val(r.p,e.key()),val(r.q,e.key()));
        for(Map.Entry<String,Metrics> x:ms.entrySet()){
            Metrics m=x.getValue();
            // Negative-control labels are artificial, not known biological truth. Null calls are diagnostic.
            row(w,d.type,d.label,d.batch,model,x.getKey(),m.records,m.alts,m.tests,m.altTested,m.nullTested,m.rawFalse,m.rawTrue,m.called,m.nullCalls,m.altCalls,fmt(m.fpr()),d.type.equals("simulation")?fmt(m.fdp()):"NA",fmt(m.power()));
            summaries.computeIfAbsent(d.type+"\t"+d.label+"\t"+model+"\t"+x.getKey(),k->new Summary()).add(m);
        }
    }
    static void summarize(Path path)throws IOException{
        try(PrintWriter w=new PrintWriter(Files.newBufferedWriter(path))){
            w.println("design\tsource_condition\tmodel\tscope\tbatches\tmean_calls\tfraction_any_calls\tmean_nominal_null_raw_FPR\tmean_FDP_all_batches\tMCSE_FDP\tmean_power_all_alternatives");
            for(Map.Entry<String,Summary> en:summaries.entrySet()){
                Summary s=en.getValue();boolean sim=en.getKey().startsWith("simulation\t");
                double mean=s.fdp/s.n;
                double se=s.n>1?Math.sqrt(Math.max(0,(s.fdp2-s.n*mean*mean)/(s.n-1))/s.n):Double.NaN;
                w.println(en.getKey()+"\t"+s.n+"\t"+fmt(s.calls/s.n)+"\t"+fmt(s.any/(double)s.n)+"\t"+fmt(s.nfpr==0?Double.NaN:s.fpr/s.nfpr)+"\t"+(sim?fmt(mean):"NA")+"\t"+(sim?fmt(se):"NA")+"\t"+fmt(s.npower==0?Double.NaN:s.power/s.npower));
            }
        }
    }
    static int[] indices(String condition){return java.util.stream.IntStream.range(0,N).filter(i->conditions.get(i).equals(condition)).toArray();}
    static int[] orderedIndices(){return java.util.stream.IntStream.range(0,N).toArray();}
    static int[] nativeLabels(String ctrl,String kase){
        int[] a=new int[N];for(int i=0;i<N;i++){require(conditions.get(i).equals(ctrl)||conditions.get(i).equals(kase),"Unexpected condition");a[i]=conditions.get(i).equals(ctrl)?0:1;}return a;
    }
    static Design negative(String condition,int batch,int[] donors,Random rng,Set<Integer> used){
        int n=donors.length;require(n%2==0&&n<30&&n/2>=minRep,"Negative control requires even sample count and sufficient replication");
        int mask=0,all=(1<<n)-1;
        do {mask=rng.nextInt(1<<n);}while(Integer.bitCount(mask)!=n/2||!used.add(Math.min(mask,all^mask)));
        int[] labels=new int[n];for(int i=0;i<n;i++)labels[i]=(mask>>>i)&1;
        return shared("negative_control",condition,batch,donors,labels);
    }
    static Event injectionEvent(Gene g,int[] pool,Random rnd){
        List<Event> good=new ArrayList<>();
        for(Event e:g.events){
            int eligible=0,nonzero=0;long[] sums=new long[e.counts[0].length];
            for(int s:pool)if(e.evidence[s]>=minEvidence){eligible++;for(int j=0;j<sums.length;j++)sums[j]+=e.counts[s][j];}
            for(long a:sums)if(a>0)nonzero++;
            if(eligible>=minRep&&nonzero>=2)good.add(e);
        }
        return good.isEmpty()?null:good.get(rnd.nextInt(good.size()));
    }
    static Design simulated(String condition,int batch,int[] pool,int simGenes,int reps,Random rnd,PrintWriter truth){
        List<Gene> selected=new ArrayList<>(genes);Collections.shuffle(selected,rnd);
        selected=new ArrayList<>(selected.subList(0,Math.min(simGenes,selected.size())));
        Map<Gene,Observation> m=new HashMap<>();
        Map<Gene,Event> candidates=new LinkedHashMap<>();
        List<Gene> eligible=new ArrayList<>();
        for(Gene g:selected){
            int[] donors=new int[2*reps],lab=new int[2*reps];for(int k=0;k<donors.length;k++){donors[k]=pool[rnd.nextInt(pool.length)];lab[k]=(k<reps?0:1);}
            m.put(g,new Observation(donors,lab));
            Event e=injectionEvent(g,pool,rnd);
            if(e!=null){candidates.put(g,e);eligible.add(g);}
        }
        int target=selected.size()/5;require(eligible.size()>=target,"Too few eligible genes for 20% truth; do not silently change design");
        Collections.shuffle(eligible,rnd);
        for(Gene g:eligible.subList(0,target)){
            Event e=candidates.get(g);Observation o=m.get(g);o.injected=e;
            long[] sums=new long[e.counts[0].length];
            for(int s:pool)if(e.evidence[s]>=minEvidence)for(int j=0;j<sums.length;j++)sums[j]+=e.counts[s][j];
            Integer[] ranks=new Integer[sums.length];for(int j=0;j<ranks.length;j++)ranks[j]=j;
            Arrays.sort(ranks,(a,b)->Long.compare(sums[b],sums[a]));
            o.from=ranks[0];o.to=ranks[1];

        }
        for(Gene g:selected){
            Observation o=m.get(g);
            row(truth,condition,batch,g.id,o.injected==null?"NA":o.injected.key(),
                    o.injected==null?"NA":Integer.toString(o.from+1),
                    o.injected==null?"NA":Integer.toString(o.to+1));
        }
        // Preserve the native event-only context at the same sampling fraction
        // as emitted genes. These additional genes are null at event level and
        // do not enter gene BH or the 20% injected emitted-gene truth target.
        double fraction=selected.size()/(double)genes.size();
        List<Gene> context=new ArrayList<>();
        for(Gene g:geneMap.values())if(g.planned<0)context.add(g);
        Collections.shuffle(context,rnd);
        int contextN=(int)Math.round(fraction*context.size());
        for(Gene g:context.subList(0,contextN)){
            int[] donors=new int[2*reps],lab=new int[2*reps];
            for(int k=0;k<donors.length;k++){donors[k]=pool[rnd.nextInt(pool.length)];lab[k]=(k<reps?0:1);}
            m.put(g,new Observation(donors,lab));
            row(truth,condition,batch,g.id,"NA","NA","NA");
        }
        // Truth assigned in the empirical donor distribution, not redefined by the sampled counts.
        return new Design("simulation",condition,batch,selected,m);
    }
    static void execute(Design d,PrintWriter metrics,Path output)throws IOException{
        for(String model:MODELS){
            System.out.println(d.type+" "+d.label+" batch="+d.batch+" model="+model+" emitted_genes="+d.genes.size()+" event_only_genes="+(d.obs.size()-d.genes.size()));
            report(d,model,fit(d,model),metrics);
        }
        summarize(output.resolve("summary.tsv"));
    }
    public static void main(String[] args)throws Exception{
        require(args.length==11,"Usage: samples.tsv moderated-dir ql-dir output control case minEvidence minRep negativeSplits simBatches simGenes");
        Path sheet=Paths.get(args[0]),mod=Paths.get(args[1]),ql=Paths.get(args[2]),out=Paths.get(args[3]);
        String ctrl=args[4],kase=args[5];minEvidence=Integer.parseInt(args[6]);minRep=Integer.parseInt(args[7]);
        int splits=Integer.parseInt(args[8]),batches=Integer.parseInt(args[9]),simGenes=Integer.parseInt(args[10]);
        require(splits>=0&&batches>=0&&simGenes>0&&minRep>=2,"Invalid settings");
        Files.createDirectories(out);
        read(sheet,mod.resolve("details"));
        try(PrintWriter context=new PrintWriter(Files.newBufferedWriter(out.resolve("native_event_only_genes.tsv")))){
            row(context,"gene_id","native_events","TUTR","ALE","IPA");
            for(Gene g:geneMap.values())if(g.planned<0){
                long tutr=g.events.stream().filter(e->e.family.equals("TUTR")).count();
                long ale=g.events.stream().filter(e->e.family.equals("ALE")).count();
                long ipa=g.events.stream().filter(e->e.family.equals("IPA")).count();
                row(context,g.id,g.events.size(),tutr,ale,ipa);
            }
        }
        int[] labels=nativeLabels(ctrl,kase);
        int[] ctrlPool=indices(ctrl),casePool=indices(kase);
        require(ctrlPool.length==casePool.length,"Expected balanced design");
        require(ctrlPool.length>=minRep,"Insufficient samples");
        require(splits<=50,"Maximum 50 unique 5v5 splits requested per condition");
        try(PrintWriter replay=new PrintWriter(Files.newBufferedWriter(out.resolve("native_replay.tsv")))){
            row(replay,"model","scope","records","tested","called","mismatches");
            Design original=shared("original","actual",0,orderedIndices(),labels);
            verify(mod.resolve("details"),MODELS[0],fit(original,MODELS[0]),replay);
            verify(ql.resolve("details"),MODELS[1],fit(original,MODELS[1]),replay);
        }
        if(splits==0&&batches==0){System.out.println("Replay-only mode complete.");return;}
        try(PrintWriter metrics=new PrintWriter(Files.newBufferedWriter(out.resolve("batch_metrics.tsv")));
            PrintWriter assignments=new PrintWriter(Files.newBufferedWriter(out.resolve("negative_split_assignments.tsv")));
            PrintWriter truth=new PrintWriter(Files.newBufferedWriter(out.resolve("simulation_injected_truth.tsv")))){
            row(metrics,"design","source_condition","batch","model","scope","records","assigned_alternatives","tested","alt_tested","null_tested","raw_null_calls","raw_alt_calls","FDR_calls","nominal_null_calls","true_alt_calls","nominal_null_raw_FPR","FDP","BH_power_all_alternatives");
            row(assignments,"source_condition","batch","sample","artificial_condition");
            row(truth,"source_condition","batch","gene_id","injected_event","donor_feature_rank","recipient_feature_rank");
            for(String cond:new String[]{ctrl,kase}){
                int[] pool=indices(cond);
                for(int b=1;b<=batches;b++){
                    long seed=SEED+100000L*(cond.equals(ctrl)?1:2)+b;
                    execute(simulated(cond,b,pool,simGenes,ctrlPool.length,new Random(seed),truth),metrics,out);
                }
            }
            for(String cond:new String[]{ctrl,kase}){
                int[] pool=indices(cond);Set<Integer> used=new HashSet<>();Random rng=new Random(SEED+2000000L+(cond.equals(ctrl)?1:2));
                for(int b=1;b<=splits;b++){
                    Design d=negative(cond,b,pool,rng,used);
                    Observation ob=d.obs.get(genes.get(0));
                    for(int j=0;j<pool.length;j++)row(assignments,cond,b,samples.get(pool[j]),ob.labels[j]);
                    execute(d,metrics,out);
                }
            }
        }
        Files.write(out.resolve("COMPLETE"),Arrays.asList("Native gene and event replay passed; requested designs completed."),StandardCharsets.UTF_8);
    }
}
