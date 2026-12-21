package org.apaura.output;

import org.apaura.analysis.ArchitectureAnalysis;
import org.apaura.analysis.DifferentialApa;
import org.apaura.model.SiteCluster;
import org.apaura.model.Strand;
import java.util.*;

public final class ObservedMechanismChecks {
    static void require(boolean condition, String message) {
        if (!condition) throw new AssertionError(message);
    }
    static void near(double a, double b) {
        require(Math.abs(a-b) < 1e-10, a + " != " + b);
    }
    static ObservedMechanisms.Labels labels(boolean eligible, boolean candidate,
            DifferentialApa.GeneResult gene, ArchitectureAnalysis.Metrics m,
            List<SiteCluster> sites, List<DifferentialApa.SiteResult> tests) {
        return ObservedMechanisms.classify(eligible, candidate, gene, m, sites, tests, .10,.10,.10,.10);
    }
    static void expect(ObservedMechanisms.Labels l, String changed, String primary) {
        require(l.changed.equals(changed) && l.primary.equals(primary),
                l.changed + "/" + l.primary + " expected " + changed + "/" + primary);
    }
    public static void main(String[] args) {
        List<SiteCluster> sites = new ArrayList<SiteCluster>();
        List<DifferentialApa.SiteResult> tests = new ArrayList<DifferentialApa.SiteResult>();
        // A rare terminal family changes dramatically, but an IPA compartment gains more total mass.
        double[] c={.05,.0,.75,.20}, t={.0,.05,.35,.60};
        for(int i=0;i<4;i++) {
            SiteCluster s=new SiteCluster("P"+i,"chr1",Strand.PLUS,100+i,100+i,100+i);
            s.terminalExon=i<3; s.terminalStructureAnchor0=i<2?100:i==2?200:-1;
            sites.add(s);
            DifferentialApa.SiteResult z=new DifferentialApa.SiteResult();
            z.site=s; z.controlPau=c[i]; z.casePau=t[i]; z.p=1e-100; z.q=1e-100; tests.add(z);
        }
        double[] score=ObservedMechanisms.terminalScores(sites,tests);
        near(score[0],.025); near(score[1],.05);
        DifferentialApa.GeneResult g=new DifferentialApa.GeneResult();
        ArchitectureAnalysis.Metrics m=new ArchitectureAnalysis.Metrics();
        g.aleSwitchIndex=.3; g.aleDirection="switch";
        g.ipaDirection="gain"; g.deltaIpaUsage=.4;
        g.tutrDirection="shortening"; g.tutrShiftMagnitude=1.0;
        expect(labels(false,true,g,m,sites,tests),"not_tested","not_tested");
        expect(labels(true,false,g,m,sites,tests),"none","none");
        expect(labels(true,true,g,m,sites,tests),"IPA+ALE+TUTR","IPA");
        // Reversal retains absolute ranking.
        for(DifferentialApa.SiteResult z:tests) {double v=z.controlPau;z.controlPau=z.casePau;z.casePau=v;}
        double[] rev=ObservedMechanisms.terminalScores(sites,tests);
        near(rev[0],score[0]);near(rev[1],score[1]);
        g.ipaDirection="loss"; g.deltaIpaUsage=-.4;
        expect(labels(true,true,g,m,sites,tests),"IPA+ALE+TUTR","IPA");
        // No legacy site q-values are required, and the deliberately lower raw IPA score wins.
        for(DifferentialApa.SiteResult z:tests){z.p=Double.NaN;z.q=Double.NaN;}
        expect(labels(true,true,g,m,sites,tests),"IPA+ALE+TUTR","IPA");
        g.aleDirection="stable";g.tutrDirection="stable";
        g.internalExonDirection="gain";m.deltaInternalUsage=.4;
        expect(labels(true,true,g,m,sites,tests),"IPA+internal_exon","multiple");
        g.internalExonDirection="stable";
        expect(labels(true,true,g,m,sites,tests),"IPA","IPA");
        g.ipaDirection="stable";
        expect(labels(true,true,g,m,sites,tests),"unresolved","unresolved");
        g.ipaDirection="gain";g.tutrDirection="redistribution"; tests.get(0).controlPau=Double.NaN;
        expect(labels(true,true,g,m,sites,tests),"IPA+TUTR","unresolved");
        System.out.println("PASS: observed mechanisms, switch inclusion, gene eligibility, weighted primary, reversal, tie, missing score, no site p/q dependence");
    }
}
