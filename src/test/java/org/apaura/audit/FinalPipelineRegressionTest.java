package org.apaura.audit;
import org.apaura.rbp.RbpEnrichment;
import org.apaura.util.Citation;
import org.junit.jupiter.api.Test;
import java.lang.reflect.Method;
import static org.junit.jupiter.api.Assertions.*;
class FinalPipelineRegressionTest {
    double odds(int a,int n,int b,int m)throws Exception{
        Method f=RbpEnrichment.class.getDeclaredMethod("oddsRatio",int.class,int.class,int.class,int.class);
        f.setAccessible(true);return (Double)f.invoke(null,a,n,b,m);
    }
    @Test void noHitsNotEnriched()throws Exception{assertEquals(1.0,odds(0,10,0,30),0.0);}
    @Test void allHitsNotEnriched()throws Exception{assertEquals(1.0,odds(10,10,30,30),0.0);}
    @Test void informativeOddsUnchanged()throws Exception{assertEquals((5.5*28.5)/(5.5*2.5),odds(5,10,2,30),1e-12);}
    @Test void citationSurnameFirst(){assertTrue(Citation.CITATION.contains("Niewold E,"));assertEquals("0.10.1",Citation.VERSION);}
}
