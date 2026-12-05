import java.io.*;
import java.util.*;
import org.apaura.stats.ModeratedDirichletMultinomial;
import org.apaura.stats.MultipleTesting;
import org.apaura.stats.DirichletMultinomial;

public class OracleCalibration {

    static class Gene {
        List<int[]> counts = new ArrayList<>();
        List<Integer> groups = new ArrayList<>();
    }

    static void runBatch(
            String batch,
            Map<String,Gene> genes,
            PrintWriter out) {

        final double precision = 20.0;

        Map<String,Double> pvalues = new LinkedHashMap<>();

        for (Map.Entry<String,Gene> entry : genes.entrySet()) {

            Gene g = entry.getValue();

            int[][] counts = g.counts.toArray(new int[0][]);
            int[] groups = g.groups.stream()
                    .mapToInt(Integer::intValue).toArray();

            DirichletMultinomial.TestResult r =
                    DirichletMultinomial.testTwoGroup(
                            counts, groups, precision);

            if (r.converged && Double.isFinite(r.pvalue)
                    && r.pvalue >= 0 && r.pvalue <= 1) {
                pvalues.put(entry.getKey(), r.pvalue);
            }
        }

        double[] p = pvalues.values().stream()
                .mapToDouble(Double::doubleValue).toArray();

        double[] q = p.length > 0
                ? MultipleTesting.bh(p) : new double[0];

        Map<String,Double> adjusted = new LinkedHashMap<>();

        int i = 0;
        for (String id : pvalues.keySet()) {
            adjusted.put(id,q[i++]);
        }

        for (String id : genes.keySet()) {

            boolean ok = adjusted.containsKey(id);

            out.println(batch+"\t"+id+"\t"
                    +(ok ? pvalues.get(id) : "NA")+"\t"
                    +(ok ? adjusted.get(id) : "NA")+"\t"
                    +precision+"\t"+precision+"\t"+ok);
        }

        out.flush();

        System.err.println(batch+" tested="+pvalues.size()
                +"/"+genes.size()+" precision="+precision);
    }

    public static void main(String[] args) throws Exception {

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
