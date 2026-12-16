package org.apaura.stats;

import java.util.Arrays;
import java.util.List;
import java.util.Random;

/**
 * Candidate DM likelihood-ratio inference with condition-specific precision,
 * moderated by an empirical-Bayes prior and calibrated by a parametric bootstrap.
 *
 * Precision (phi) for each condition is described on a fixed log-spaced grid.
 * A prior over that grid is fitted by EM to independent training genes; each
 * tested gene then has a posterior over phi from its own Cox-Reid-adjusted
 * DM likelihood. The LR statistic uses the posterior mean of log phi, and every
 * bootstrap draw simulates under a phi drawn from that posterior, so the null
 * distribution carries the uncertainty of phi instead of a single plug-in value.
 * A fitted-null (not exact composite-null) bootstrap; no chi-square fallback.
 *
 * Calibration in simulation (fresh null genes, unequal dispersion, B = 199, 2,000 genes each):
 * 5.8% rejected at 0.05 with 3 replicates per condition, 5.0% with 6, but 9.0% with 2, because
 * the per-condition precision likelihood overstates precision from two samples. The default
 * entry point therefore requires {@link #MIN_REPLICATES} per condition; validation code may pass 2
 * explicitly. With B = 199 draws p-values cannot fall below 0.005, too coarse for genome-wide BH.
 */
public final class ModeratedDmBootstrap {
    private ModeratedDmBootstrap() {}

    // Grid of precisions phi: 40 log-spaced values, 0.5 .. 5000 (rho = 1/(1+phi) from ~2e-4 to 2/3).
    static final int GRID = 40;
    static final double PHI_MIN = 0.5, PHI_MAX = 5000;
    static final double[] LOG_PHI = new double[GRID];
    static final double LOG_STEP = Math.log(PHI_MAX / PHI_MIN) / (GRID - 1);
    static { for (int k = 0; k < GRID; k++) LOG_PHI[k] = Math.log(PHI_MIN) + k * LOG_STEP; }
    private static final int EM_ITERATIONS = 300, STOP_HITS = 20, MIN_TRAINING = 20;
    /** Fewest replicates per condition at which the bootstrap was calibrated in simulation. */
    public static final int MIN_REPLICATES = 3;

    /** Prior over the phi grid, one distribution per condition. */
    public static final class Prior {
        final double[][] weights;        // [condition][grid], each sums to 1
        public final double rho0, rho1;  // prior mean of rho = 1/(1+phi), for reporting
        Prior(double[][] w) {
            weights = w;
            rho0 = meanRho(w[0]); rho1 = meanRho(w[1]);
        }
        /** Fixed prior without training data: log-normal on phi centred at 1/rho - 1, sd 1 on the log scale. */
        public Prior(double a, double b) {
            this(new double[][]{logNormal(a), logNormal(b)});
        }
        private static double[] logNormal(double rho) {
            if (!(rho > 0 && rho < 1)) throw new IllegalArgumentException("invalid prior rho");
            double centre = Math.log(1 / rho - 1);
            double[] w = new double[GRID];
            for (int k = 0; k < GRID; k++) { double z = LOG_PHI[k] - centre; w[k] = Math.exp(-0.5 * z * z); }
            return normalise(w);
        }
        private static double meanRho(double[] w) {
            double m = 0; for (int k = 0; k < GRID; k++) m += w[k] / (1 + Math.exp(LOG_PHI[k])); return m;
        }
    }

    /** Diagnostic (oracle) prior: all mass at the grid cells nearest the given precisions. */
    public static Prior fixedPrecision(double phi0, double phi1) {
        return new Prior(new double[][]{pointMass(phi0), pointMass(phi1)});
    }
    private static double[] pointMass(double phi) {
        if (!(phi > 0) || !Double.isFinite(phi)) throw new IllegalArgumentException("invalid precision");
        int best = 0;
        for (int k = 1; k < GRID; k++) if (Math.abs(LOG_PHI[k] - Math.log(phi)) < Math.abs(LOG_PHI[best] - Math.log(phi))) best = k;
        double[] w = new double[GRID]; w[best] = 1; return w;
    }

    public static final class Result {
        public final double p, lr, phi0, phi1;
        public final int draws, exceedances, failed;
        public final String status;
        Result(double p, double lr, double a, double b, int d, int e, int f, String s) {
            this.p = p; this.lr = lr; phi0 = a; phi1 = b; draws = d; exceedances = e; failed = f; status = s;
        }
    }

    // ---------- input checks ----------
    private static int total(int[] row) {
        int n = 0;
        for (int x : row) { if (x < 0) throw new IllegalArgumentException("negative count"); n = Math.addExact(n, x); }
        return n;
    }
    private static void validate(int[][] x, int[] g) {
        if (x == null || g == null || x.length != g.length || x.length == 0 || x[0].length < 2)
            throw new IllegalArgumentException("invalid matrix");
        for (int i = 0; i < x.length; i++)
            if (x[i].length != x[0].length || g[i] < 0 || g[i] > 1) throw new IllegalArgumentException("invalid row or label");
    }
    private static double[] normalise(double[] w) {
        double s = 0; for (double v : w) s += v;
        double[] out = new double[w.length]; for (int k = 0; k < w.length; k++) out[k] = w[k] / s; return out;
    }

    // ---------- likelihood of phi for one condition ----------
    /**
     * Cox-Reid-adjusted DM log-likelihood of phi for the samples of one condition,
     * on the grid. The mean is the precision-weighted average of sample proportions
     * (weights m(1+phi)/(m+phi), the inverse DM variance factor); the adjustment
     * -0.5 (K-1) log(sum of weights) plays the role of REML and removes the
     * downward bias in overdispersion when the mean is estimated from few samples.
     * Returns null when the condition has no information on phi (fewer than two
     * sampled replicates, or a single observed category).
     */
    static double[] logLikelihoodGrid(int[][] x, int[] g, int group) {
        int n = 0, k = x[0].length;
        long[] pooled = new long[k];
        for (int i = 0; i < x.length; i++) if (g[i] == group && total(x[i]) > 0) {
            n++; for (int j = 0; j < k; j++) pooled[j] += x[i][j];
        }
        int active = 0; for (long c : pooled) if (c > 0) active++;
        if (n < 2 || active < 2) return null;
        double[] ll = new double[GRID];
        for (int t = 0; t < GRID; t++) {
            double phi = Math.exp(LOG_PHI[t]);
            double[] mean = new double[k]; double wsum = 0;
            for (int i = 0; i < x.length; i++) {
                if (g[i] != group) continue; int m = total(x[i]); if (m == 0) continue;
                double w = m * (1 + phi) / (m + phi); wsum += w;
                for (int j = 0; j < k; j++) mean[j] += w * x[i][j] / (double) m;
            }
            for (int j = 0; j < k; j++) mean[j] /= wsum;
            double value = 0;
            for (int i = 0; i < x.length; i++) {
                if (g[i] != group) continue; int m = total(x[i]); if (m == 0) continue;
                value += DirichletMultinomial.logGamma(phi) - DirichletMultinomial.logGamma(m + phi);
                for (int j = 0; j < k; j++) if (mean[j] > 0) {
                    double a = phi * mean[j];
                    value += DirichletMultinomial.logGamma(x[i][j] + a) - DirichletMultinomial.logGamma(a);
                }
            }
            ll[t] = value - 0.5 * (active - 1) * Math.log(wsum);
        }
        return ll;
    }

    /** Posterior over the grid for one condition; the prior itself when the data carry no information. */
    static double[] posterior(int[][] x, int[] g, int group, Prior prior) {
        double[] ll = logLikelihoodGrid(x, g, group);
        double[] w = prior.weights[group];
        if (ll == null) return w.clone();
        double max = Double.NEGATIVE_INFINITY;
        for (int t = 0; t < GRID; t++) if (w[t] > 0) max = Math.max(max, ll[t]);
        double[] post = new double[GRID];
        for (int t = 0; t < GRID; t++) post[t] = w[t] > 0 ? w[t] * Math.exp(ll[t] - max) : 0;
        return normalise(post);
    }

    // ---------- prior training ----------
    /**
     * Fit the grid prior for each condition by EM (nonparametric maximum likelihood)
     * on independent training genes. Uses design labels only, never truth labels.
     */
    public static Prior train(List<int[][]> genes, int[] labels) {
        double[][] weights = new double[2][];
        for (int group = 0; group < 2; group++) {
            java.util.ArrayList<double[]> lik = new java.util.ArrayList<double[]>();
            for (int[][] x : genes) {
                validate(x, labels);
                double[] ll = logLikelihoodGrid(x, labels, group);
                if (ll == null) continue;
                double max = Double.NEGATIVE_INFINITY; for (double v : ll) max = Math.max(max, v);
                double[] l = new double[GRID]; for (int t = 0; t < GRID; t++) l[t] = Math.exp(ll[t] - max);
                lik.add(l);
            }
            if (lik.size() < MIN_TRAINING)
                throw new IllegalArgumentException("need >=" + MIN_TRAINING + " independent informative training genes per condition");
            double[] w = new double[GRID]; Arrays.fill(w, 1.0 / GRID);
            for (int it = 0; it < EM_ITERATIONS; it++) {
                double[] next = new double[GRID];
                for (double[] l : lik) {
                    double s = 0; for (int t = 0; t < GRID; t++) s += w[t] * l[t];
                    for (int t = 0; t < GRID; t++) next[t] += w[t] * l[t] / s;
                }
                w = normalise(next);
            }
            weights[group] = w;
        }
        return new Prior(weights);
    }

    /** Posterior mean of log phi per condition, as phi: the precision used by the statistic. */
    public static double[] precision(int[][] x, int[] g, Prior prior) {
        validate(x, g);
        double[] phi = new double[2];
        for (int group = 0; group < 2; group++) {
            double[] post = posterior(x, g, group, prior);
            double m = 0; for (int t = 0; t < GRID; t++) m += post[t] * LOG_PHI[t];
            phi[group] = Math.exp(m);
        }
        return phi;
    }

    /** Posterior mean and standard deviation of log phi, per condition: {{mean0, sd0}, {mean1, sd1}}. */
    public static double[][] posteriorLogPhi(int[][] x, int[] g, Prior prior) {
        validate(x, g);
        double[][] out = new double[2][2];
        for (int group = 0; group < 2; group++) {
            double[] post = posterior(x, g, group, prior); double m = 0, v = 0;
            for (int t = 0; t < GRID; t++) m += post[t] * LOG_PHI[t];
            for (int t = 0; t < GRID; t++) v += post[t] * (LOG_PHI[t] - m) * (LOG_PHI[t] - m);
            out[group][0] = m; out[group][1] = Math.sqrt(v);
        }
        return out;
    }
    /** Prior mass on phi in [lo, hi] for one condition. */
    public static double priorMass(Prior prior, int group, double lo, double hi) {
        double s = 0;
        for (int t = 0; t < GRID; t++) { double phi = Math.exp(LOG_PHI[t]); if (phi >= lo && phi <= hi) s += prior.weights[group][t]; }
        return s;
    }

    /** One phi from the posterior: a grid cell by its probability, then uniform within the cell (log scale). */
    private static double drawPhi(double[] post, Random r) {
        double u = r.nextDouble(), c = 0; int t = GRID - 1;
        for (int k = 0; k < GRID; k++) { c += post[k]; if (u < c) { t = k; break; } }
        double lo = Math.max(LOG_PHI[0], LOG_PHI[t] - 0.5 * LOG_STEP), hi = Math.min(LOG_PHI[GRID - 1], LOG_PHI[t] + 0.5 * LOG_STEP);
        return Math.exp(lo + (hi - lo) * r.nextDouble());
    }

    // ---------- LR statistic ----------
    private static int[][] group(int[][] x, int[] g, int k) {
        int n = 0; for (int a : g) if (a == k) n++;
        int[][] y = new int[n][]; int j = 0;
        for (int i = 0; i < x.length; i++) if (g[i] == k) y[j++] = x[i];
        return y;
    }
    private static int[][] collapse(int[][] x, int[][] bins) {
        int[][] y = new int[x.length][bins.length];
        for (int i = 0; i < x.length; i++) for (int j = 0; j < bins.length; j++) for (int k : bins[j]) y[i][j] = Math.addExact(y[i][j], x[i][k]);
        return y;
    }
    private static final class Fit { double[] parentPhi, phi, mean; double[][] parentMean; double lr; }

    /** LR of group-specific vs shared composition over the bins, at the posterior-mean precision. */
    private static Fit fit(int[][] x, int[] labels, int[][] bins, Prior prior) {
        int[][] y = collapse(x, bins); for (int[] row : y) if (total(row) == 0) return null;
        Fit f = new Fit(); f.parentPhi = precision(x, labels, prior); f.phi = new double[2]; f.parentMean = new double[2][];
        boolean identity = bins.length == x[0].length;
        for (int b = 0; b < bins.length; b++) identity &= bins[b].length == 1 && bins[b][0] == b;
        double full = 0;
        for (int g = 0; g < 2; g++) {
            DirichletMultinomial.FitResult parent = DirichletMultinomial.fitOneGroup(group(x, labels, g), f.parentPhi[g]);
            if (!parent.converged || !Double.isFinite(parent.logLikelihood)) return null;
            f.parentMean[g] = parent.proportions;
            double mass = 0; for (int[] bin : bins) for (int j : bin) mass += parent.proportions[j];
            f.phi[g] = identity ? f.parentPhi[g] : f.parentPhi[g] * Math.min(1, mass);
            if (!(f.phi[g] > 0)) return null;
            DirichletMultinomial.FitResult alt = identity ? parent : DirichletMultinomial.fitOneGroup(group(y, labels, g), f.phi[g]);
            if (!alt.converged || !Double.isFinite(alt.logLikelihood)) return null;
            full += alt.logLikelihood;
        }
        double[] rowPhi = new double[x.length]; for (int i = 0; i < x.length; i++) rowPhi[i] = f.phi[labels[i]];
        DirichletMultinomial.FitResult nul = DirichletMultinomial.fitOneGroup(y, rowPhi);
        if (!nul.converged || !Double.isFinite(nul.logLikelihood)) return null;
        double lr = 2 * (full - nul.logLikelihood); if (lr < -1e-5) return null;
        f.lr = Math.max(0, lr); f.mean = nul.proportions; return f;
    }

    /**
     * Bins partition the selected parent columns; unselected counts are conditioned on.
     * A gene uses singleton bins, a PAS or aggregate mechanism uses binary bins,
     * a conditional branch uses its own subset. The parent precision is shared by all.
     */
    public static Result test(int[][] parent, int[] labels, int[][] bins, Prior prior, int maxDraws, long seed) {
        return test(parent, labels, bins, prior, maxDraws, seed, MIN_REPLICATES);
    }

    /** As above, with an explicit replicate minimum (at least 2); below {@link #MIN_REPLICATES} only for validation experiments. */
    public static Result test(int[][] parent, int[] labels, int[][] bins, Prior prior, int maxDraws, long seed, int minReplicates) {
        if (minReplicates < 2) throw new IllegalArgumentException("minReplicates must be at least 2");
        validate(parent, labels);
        if (maxDraws < 99 || bins == null || bins.length < 2) throw new IllegalArgumentException("invalid bootstrap design");
        boolean[] seen = new boolean[parent[0].length];
        for (int[] b : bins) {
            if (b.length == 0) throw new IllegalArgumentException("empty bin");
            for (int j : b) { if (j < 0 || j >= seen.length || seen[j]) throw new IllegalArgumentException("overlapping/invalid bins"); seen[j] = true; }
        }
        int[] n = new int[2];
        for (int i = 0; i < parent.length; i++) { n[labels[i]]++; if (total(parent[i]) == 0) return na("missing_sample_evidence"); }
        if (n[0] < minReplicates || n[1] < minReplicates) return na("insufficient_replicates");
        int[][] observed = collapse(parent, bins);
        for (int[] row : observed) if (total(row) == 0) return na("missing_conditional_evidence");
        int active = 0;
        for (int j = 0; j < bins.length; j++) { long sum = 0; for (int[] row : observed) sum += row[j]; if (sum > 0) active++; }
        if (active < 2) return na("insufficient_active_features");
        Fit f = fit(parent, labels, bins, prior); if (f == null) return na("fit_failed");

        // Nested DM factorization under the null. For a bin absent in one group,
        // use pooled observed composition within that bin, a boundary nuisance rule.
        double[][][] within = new double[2][bins.length][];
        for (int g = 0; g < 2; g++) for (int b = 0; b < bins.length; b++) {
            double[] v = new double[bins[b].length]; double sum = 0;
            for (int j = 0; j < v.length; j++) { v[j] = f.parentMean[g][bins[b][j]]; sum += v[j]; }
            if (sum == 0) { for (int j = 0; j < v.length; j++) { for (int[] row : parent) v[j] += row[bins[b][j]]; sum += v[j]; } }
            if (sum == 0) Arrays.fill(v, 1.0 / v.length); else for (int j = 0; j < v.length; j++) v[j] /= sum;
            within[g][b] = v;
        }
        // Precision uncertainty: each draw simulates under a phi drawn from the gene's posterior.
        double[][] post = {posterior(parent, labels, 0, prior), posterior(parent, labels, 1, prior)};
        double[] scale = {f.phi[0] / f.parentPhi[0], f.phi[1] / f.parentPhi[1]};
        Random r = new Random(seed); int hits = 0, fail = 0, draw = 0;
        while (draw < maxDraws && hits < STOP_HITS) {
            double[] phiStar = {drawPhi(post[0], r) * scale[0], drawPhi(post[1], r) * scale[1]};
            int[][] sim = new int[parent.length][];
            for (int i = 0; i < sim.length; i++) {
                sim[i] = parent[i].clone(); int g = labels[i];
                int[] agg = sample(total(observed[i]), f.mean, phiStar[g], r);
                for (int b = 0; b < bins.length; b++) {
                    int[] v = sample(agg[b], within[g][b], phiStar[g] * f.mean[b], r);
                    for (int j = 0; j < v.length; j++) sim[i][bins[b][j]] = v[j];
                }
            }
            Fit refit = fit(sim, labels, bins, prior); draw++;
            if (refit == null) { fail++; hits++; } else if (refit.lr >= f.lr - 1e-8) hits++;
        }
        // Sequential Monte Carlo rank p (Besag-Clifford); fitted nuisance means remain a plug-in.
        double p = hits == STOP_HITS ? hits / (double) draw : (hits + 1.0) / (draw + 1.0);
        if (fail * 20L > draw) p = Double.NaN;
        return new Result(p, f.lr, f.parentPhi[0], f.parentPhi[1], draw, hits, fail,
                Double.isFinite(p) ? "provisional_bootstrap" : "excess_failed_refits");
    }
    private static Result na(String s) { return new Result(Double.NaN, Double.NaN, Double.NaN, Double.NaN, 0, 0, 0, s); }

    // ---------- exact DM simulation (unchanged) ----------
    /** Exact DM simulation at fixed total, including structural-zero categories. */
    public static int[] sample(int n,double[] p,double phi,Random r){
        int[] out=new int[p.length];if(n==0)return out;
        if(n<0||!(phi>0)||!Double.isFinite(phi))throw new IllegalArgumentException("invalid DM simulation");
        int positive=0,only=-1;double mass=0;
        for(int j=0;j<p.length;j++){if(!Double.isFinite(p[j])||p[j]<0)throw new IllegalArgumentException("invalid p");if(p[j]>0){positive++;only=j;}mass+=p[j];}
        if(Math.abs(mass-1)>1e-8)throw new IllegalArgumentException("composition must sum to one");
        if(positive==1){out[only]=n;return out;}
        double[] log=new double[p.length];double max=Double.NEGATIVE_INFINITY;int last=-1;
        for(int j=0;j<p.length;j++){log[j]=p[j]==0?Double.NEGATIVE_INFINITY:logGammaDraw(phi*p[j],r);if(p[j]>0)last=j;max=Math.max(max,log[j]);}
        if(last<0||!Double.isFinite(max))throw new IllegalArgumentException("empty composition");
        double[] w=new double[p.length];double sum=0;for(int j=0;j<p.length;j++){w[j]=Math.exp(log[j]-max);sum+=w[j];}
        double[] suffix=new double[w.length+1];for(int j=w.length-1;j>=0;j--)suffix[j]=w[j]+suffix[j+1];
        int remaining=n;for(int j=0;j<last;j++){if(w[j]>0&&remaining>0){out[j]=binomial(remaining,Math.min(1,w[j]/suffix[j]),r);remaining-=out[j];}}out[last]=remaining;return out;
    }
    private static double uniform(Random r){return 1-r.nextDouble();}
    private static double logGammaDraw(double a,Random r){
        if(!(a>0))throw new IllegalArgumentException("invalid alpha");
        if(a<1)return logGammaDraw(a+1,r)+Math.log(uniform(r))/a;
        double d=a-1.0/3,c=1/Math.sqrt(9*d);
        for(;;){double z=r.nextGaussian(),v=1+c*z;if(v<=0)continue;v=v*v*v;double u=uniform(r);if(u<1-.0331*z*z*z*z||Math.log(u)<.5*z*z+d*(1-v+Math.log(v)))return Math.log(d)+Math.log(v);}
    }
    // Recursive beta order-statistic decomposition, exact binomial sampling.
    private static int binomial(int n,double p,Random r){if(n==0||p<=0)return 0;if(p>=1)return n;if(n<=32){int k=0;for(int i=0;i<n;i++)if(r.nextDouble()<p)k++;return k;}
        int a=n/2+1,b=n-a+1;double x=logGammaDraw(a,r),y=logGammaDraw(b,r);double beta=1/(1+Math.exp(y-x));
        if(beta>=p)return binomial(a-1,p/beta,r);return a+binomial(b-1,(p-beta)/(1-beta),r);
    }
}
