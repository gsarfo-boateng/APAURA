import java.io.*;
import java.util.*;
import org.apaura.stats.ModeratedDirichletMultinomial;
import org.apaura.stats.MultipleTesting;
import org.apaura.stats.DirichletMultinomial;

public class PrecisionCalibration {

    static class Gene {
        List<int[]> counts = new ArrayList<>();
        List<Integer> groups = new ArrayList<>();
    }

    static Map<String,double[]> estimates = new HashMap<>();
    static String mode;

    static void loadEstimates(String path) throws Exception {
        try (BufferedReader in = new BufferedReader(new FileReader(path))) {
            in.readLine();
            String line;

            while ((line=in.readLine())!=null) {
                String[] f = line.split("\t");

                if (!"true".equals(f[6])) continue;

                estimates.put(f[0]+"\t"+f[1],new double[]{
                        Double.parseDouble(f[4]),
                        Double.parseDouble(f[5])});
            }
        }
    }

    static void runBatch(
            String batch,
            Map<String,Gene> genes,
            PrintWriter out) {

        Map<String,Double> pvalues = new LinkedHashMap<>();
        Map<String,Double> used = new HashMap<>();

        for (Map.Entry<String,Gene> entry : genes.entrySet()) {

            String id = entry.getKey();
            double[] est = estimates.get(batch+"\t"+id);

            if (est == null) continue;

            double precision = "common".equals(mode)
                    ? est[1] : Math.min(est[0],est[1]);

            if (!Double.isFinite(precision) || precision<=0) continue;

            Gene g = entry.getValue();

            int[][] counts = g.counts.toArray(new int[0][]);
            int[] groups = g.groups.stream()
                    .mapToInt(Integer::intValue).toArray();

            DirichletMultinomial.TestResult r =
                    DirichletMultinomial.testTwoGroup(
                            counts,groups,precision);

            if (r.converged && Double.isFinite(r.pvalue)
                    && r.pvalue>=0 && r.pvalue<=1) {
                pvalues.put(id,r.pvalue);
                used.put(id,precision);
            }
        }

        double[] p = pvalues.values().stream()
                .mapToDouble(Double::doubleValue).toArray();

        double[] q = p.length>0
                ? MultipleTesting.bh(p) : new double[0];

        Map<String,Double> adjusted = new HashMap<>();

        int i = 0;
        for (String id : pvalues.keySet()) {
            adjusted.put(id,q[i++]);
        }

        for (String id : genes.keySet()) {
            boolean ok = adjusted.containsKey(id);
            double[] est = estimates.get(batch+"\t"+id);

            out.println(batch+"\t"+id+"\t"
                    +(ok ? pvalues.get(id) : "NA")+"\t"
                    +(ok ? adjusted.get(id) : "NA")+"\t"
                    +(ok ? used.get(id) : "NA")+"\t"
                    +(est==null ? "NA" : est[1])+"\t"+ok);
        }

        out.flush();

        System.err.println(batch+" "+mode
                +" tested="+pvalues.size()+"/"+genes.size());
    }

    public static void main(String[] args) throws Exception {
        mode = args[3];

        if (!"common".equals(mode) && !"capped".equals(mode)) {
            throw new IllegalArgumentException("Invalid precision mode");
        }

        loadEstimates(args[2]);


        try (BufferedReader in = new BufferedReader(
                     new FileReader(args[0]));
             PrintWriter out = new PrintWriter(args[1])) {

            out.println("batch\tgene_id\tpvalue\tfdr\t"
                    +"fitted_precision\tcommon_precision\tvalid");

            in.readLine();

            String current = null;
            String line;

            Map<String,Gene> genes = new LinkedHashMap<>();

            while ((line=in.readLine())!=null) {

                String[] f = line.split("\t");

                if (current!=null && !current.equals(f[0])) {
                    runBatch(current,genes,out);
                    genes.clear();
                }

                current = f[0];

                Gene g = genes.computeIfAbsent(
                        f[1],k -> new Gene());

                int[] counts = Arrays.stream(f[3].split(","))
                        .mapToInt(Integer::parseInt).toArray();

                g.counts.add(counts);
                g.groups.add(Integer.parseInt(f[2]));
            }

            if (!genes.isEmpty()) {
                runBatch(current,genes,out);
            }
        }
    }
}
