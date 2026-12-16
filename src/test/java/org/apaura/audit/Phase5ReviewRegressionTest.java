package org.apaura.audit;

import org.apaura.analysis.DifferentialApa;
import org.apaura.stats.ModeratedDmBootstrap;
import org.junit.jupiter.api.Test;

import java.util.Arrays;
import java.util.List;

import static org.junit.jupiter.api.Assertions.*;

/** Review round 5: gene calls rest on the gene test alone; the bootstrap enforces its replicate minimum. */
class Phase5ReviewRegressionTest {

    private static DifferentialApa.GeneResult gene(boolean legacyCall, double geneFdr, double apd) {
        DifferentialApa.GeneResult g = new DifferentialApa.GeneResult();
        g.geneId = "G";
        g.apaChange = legacyCall;
        g.changedMechanisms = legacyCall ? "TUTR" : "none";
        g.compositionFdr = geneFdr;
        g.apd = apd;
        return g;
    }

    @Test
    void geneCallFollowsGeneTestAndEffectOnly() {
        DifferentialApa.GeneResult legacyOnly = gene(true, Double.NaN, 0.5);
        DifferentialApa.GeneResult geneOnly = gene(false, 0.01, 0.2);
        DifferentialApa.GeneResult smallEffect = gene(true, 0.01, 0.05);
        DifferentialApa.GeneResult notSignificant = gene(true, 0.2, 0.5);
        List<DifferentialApa.GeneResult> genes = Arrays.asList(legacyOnly, geneOnly, smallEffect, notSignificant);

        DifferentialApa.applyGeneCandidateRule(genes, 0.05, 0.10);

        assertFalse(legacyOnly.apaChange, "no gene FDR means no call, whatever the site tests say");
        assertTrue(geneOnly.apaChange, "gene FDR and effect suffice without a site-derived mechanism");
        assertFalse(smallEffect.apaChange, "effect below min_delta_pau");
        assertFalse(notSignificant.apaChange, "gene FDR above threshold");
        assertEquals("TUTR", legacyOnly.changedMechanisms, "mechanism calls are left untouched");
        assertEquals("none", geneOnly.changedMechanisms);
    }

    private static int[][] design(int n) {
        int[][] x = new int[2 * n][];
        for (int i = 0; i < n; i++) x[i] = new int[]{90 - i, 10 + i};
        for (int i = 0; i < n; i++) x[n + i] = new int[]{20 + i, 80 - i};
        return x;
    }

    private static int[] labels(int n) {
        int[] g = new int[2 * n];
        Arrays.fill(g, n, 2 * n, 1);
        return g;
    }

    @Test
    void bootstrapRequiresThreeReplicatesUnlessValidationAsksForTwo() {
        ModeratedDmBootstrap.Prior prior = new ModeratedDmBootstrap.Prior(.05, .12);
        int[][] bins = {{0}, {1}};
        assertEquals(3, ModeratedDmBootstrap.MIN_REPLICATES);

        ModeratedDmBootstrap.Result twoDefault = ModeratedDmBootstrap.test(design(2), labels(2), bins, prior, 99, 7);
        assertTrue(Double.isNaN(twoDefault.p));
        assertEquals("insufficient_replicates", twoDefault.status);

        ModeratedDmBootstrap.Result twoValidation = ModeratedDmBootstrap.test(design(2), labels(2), bins, prior, 99, 7, 2);
        assertTrue(Double.isFinite(twoValidation.p));

        ModeratedDmBootstrap.Result threeDefault = ModeratedDmBootstrap.test(design(3), labels(3), bins, prior, 99, 7);
        assertTrue(Double.isFinite(threeDefault.p));

        assertThrows(IllegalArgumentException.class,
                () -> ModeratedDmBootstrap.test(design(3), labels(3), bins, prior, 99, 7, 1));
    }
}
