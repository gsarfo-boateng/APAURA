import java.io.*;
import java.util.*;
import org.apaura.stats.ModeratedDirichletMultinomial;
import org.apaura.stats.MultipleTesting;

public class CommonDmCalibration {

    static class Gene {
        List<int[]> counts = new ArrayList<>();
        List<Integer> groups = new ArrayList<>();
    }

    static void runBatch(
            String batch,
            Map<String,Gene> genes,
            PrintWriter out) {

        List<ModeratedDirichletMultinomial.Event> events =
                new ArrayList<>();

        for (Map.Entry<String,Gene> entry : genes.entrySet()) {

            Gene g = entry.getValue();

            int[][] counts = g.counts.toArray(new int[0][]);
            int[] groups = g.groups.stream()
                    .mapToInt(Integer::intValue).toArray();

            events.add(new ModeratedDirichletMultinomial.Event(
                    entry.getKey(), counts, groups));
        }

        ModeratedDirichletMultinomial.BatchResult fit =
                ModeratedDirichletMultinomial.testCommonPrecision(events);

        List<ModeratedDirichletMultinomial.Result> valid =
                new ArrayList<>();

        for (ModeratedDirichletMultinomial.Result r : fit.results) {
            if (r.converged && Double.isFinite(r.pvalue)
                    && r.pvalue >= 0 && r.pvalue <= 1) {
                valid.add(r);
            }
        }

        double[] p = valid.stream()
                .mapToDouble(r -> r.pvalue).toArray();

        double[] q = p.length > 0
                ? MultipleTesting.bh(p) : new double[0];

        Map<String,Double> adjusted = new HashMap<>();

        for (int i=0; i<valid.size(); i++) {
            adjusted.put(valid.get(i).id,q[i]);
        }

        for (String id : genes.keySet()) {

            ModeratedDirichletMultinomial.Result r = fit.get(id);

            boolean ok = adjusted.containsKey(id);

            out.println(batch+"\t"+id+"\t"
                    +(ok ? r.pvalue : "NA")+"\t"
                    +(ok ? adjusted.get(id) : "NA")+"\t"
                    +(ok ? r.precision : "NA")+"\t"
                    +fit.commonPrecision+"\t"+ok);
        }

        out.flush();

        System.err.println(batch+" tested="+valid.size()
                +"/"+genes.size()
                +" common_precision="+fit.commonPrecision);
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
