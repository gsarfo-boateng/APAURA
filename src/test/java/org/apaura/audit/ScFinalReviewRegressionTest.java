package org.apaura.audit;
import io.sc3utr.stats.StatMath;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
class ScFinalReviewRegressionTest {
    private List<double[]> a(int n) { return Collections.nCopies(n,new double[]{1,0,0}); }
    private List<double[]> b(int n) { return Collections.nCopies(n,new double[]{0,0,1}); }
    @Test void exactTwoVsTwo(){assertEquals(2.0/6,StatMath.permutationJsPvalue(a(2),b(2),1,1),1e-12);}
    @Test void exactThreeVsThree(){assertEquals(2.0/20,StatMath.permutationJsPvalue(a(3),b(3),999,99),1e-12);}
    @Test void exactFourVsFour(){assertEquals(2.0/70,StatMath.permutationJsPvalue(a(4),b(4),2,1),1e-12);}
    @Test void exactFiveVsFive(){assertEquals(2.0/252,StatMath.permutationJsPvalue(a(5),b(5),4,42),1e-12);}
    @Test void noDifferenceAllTied(){assertEquals(1.0,StatMath.permutationJsPvalue(a(3),a(3),1,1),1e-12);}
    @Test void resolutionReported(){assertTrue(StatMath.jsPermutationResolutionLimited(2,2,.05));assertTrue(StatMath.jsPermutationResolutionLimited(3,3,.05));assertFalse(StatMath.jsPermutationResolutionLimited(4,4,.05));}
    @Test void exactIndependentOfSeedAndBudget(){assertEquals(StatMath.permutationJsPvalue(a(3),b(3),1,1),StatMath.permutationJsPvalue(a(3),b(3),1000,101),0.0);}
    @Test void engineThrowsRatherThanExits(){assertThrows(IllegalArgumentException.class,()->io.sc3utr.Main.run(new String[]{"not-a-command"}));assertThrows(IllegalArgumentException.class,()->io.sc3utr.architecture.ArchitectureMain.run(new String[]{"not-a-command"}));}
}
