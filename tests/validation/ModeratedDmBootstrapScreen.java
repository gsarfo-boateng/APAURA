import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.*;
import org.apaura.stats.*;
/** Read independent count matrices; no truth labels read by the estimator. */
public final class ModeratedDmBootstrapScreen {
    static final String[] NAMES={"gene","site0","TUTR0","TUTR1","ALE","IPA"};
    static final int[][][] BINS={{{0},{1},{2},{3},{4}},{{0},{1,2,3,4}},{{0},{1}},{{2},{3}},{{0,1},{2,3}},{{4},{0,1,2,3}}};
    static int[][] decode(String s){String[] r=s.split(";",-1);int[][] x=new int[r.length][];for(int i=0;i<r.length;i++){String[] t=r[i].split(",",-1);x[i]=new int[t.length];for(int j=0;j<t.length;j++)x[i][j]=Integer.parseInt(t[j]);}return x;}
    static String test(String[] row,int[] labels,ModeratedDmBootstrap.Prior prior,int B,long seed){
        int[][] x=decode(row[2]);StringBuilder out=new StringBuilder();
        for(int j=0;j<NAMES.length;j++){
            ModeratedDmBootstrap.Result r=ModeratedDmBootstrap.test(x,labels,BINS[j],prior,B,seed+1000003L*Long.parseLong(row[0])+7919L*j,2);
            out.append(row[0]).append('\t').append(NAMES[j]).append('\t').append(r.p).append('\t').append(r.status).append('\t').append(r.draws).append('\t').append(r.exceedances).append('\t').append(r.failed).append('\t').append(r.phi0).append('\t').append(r.phi1).append('\n');
        }return out.toString();
    }
    public static void main(String[] a)throws Exception{
        List<String> lines=Files.readAllLines(Paths.get(a[0]));if(!lines.get(0).equals("gene\trole\tcounts"))throw new IllegalArgumentException("input header");
        int n=Integer.parseInt(a[2]),B=Integer.parseInt(a[3]),threads=Integer.parseInt(a[4]);long seed=Long.parseLong(a[5]);int[] g=new int[2*n];Arrays.fill(g,n,2*n,1);
        List<int[][]> train=new ArrayList<>();List<String[]> test=new ArrayList<>();Set<String> ids=new HashSet<>();
        for(int i=1;i<lines.size();i++){String[] row=lines.get(i).split("\t",-1);if(row.length!=3||!ids.add(row[0]))throw new IllegalArgumentException("invalid input row");if(row[1].equals("train"))train.add(decode(row[2]));else if(row[1].equals("test"))test.add(row);else throw new IllegalArgumentException("invalid role");}
        ModeratedDmBootstrap.Prior prior=ModeratedDmBootstrap.train(train,g);System.err.println("Frozen training prior: "+prior.rho0+" "+prior.rho1+"; training genes="+train.size()+"; test genes="+test.size());
        ExecutorService pool=Executors.newFixedThreadPool(threads);
        try(BufferedWriter w=Files.newBufferedWriter(Paths.get(a[1]))){w.write("gene\thypothesis\tp\tstatus\tdraws\texceedances\tfailed_refits\tphi0\tphi1\n");List<Future<String>> fs=new ArrayList<>();for(String[] row:test)fs.add(pool.submit(()->test(row,g,prior,B,seed)));for(int i=0;i<fs.size();i++){w.write(fs.get(i).get());if((i+1)%50==0)System.err.println("Completed "+(i+1)+" / "+fs.size());}}
        finally{pool.shutdownNow();}
    }
}
