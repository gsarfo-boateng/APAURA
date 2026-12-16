import java.util.*;
import org.apaura.stats.*;
public final class ModeratedDmBootstrapChecks {
    private static void require(boolean b,String m){if(!b)throw new AssertionError(m);}
    public static void run(){
        int[][] x={{90,10,0},{85,15,0},{22,78,0},{18,82,0}};int[] g={0,0,1,1};
        DirichletMultinomial.FitResult a=DirichletMultinomial.fitOneGroup(x,20),b=DirichletMultinomial.fitOneGroup(x,new double[]{20,20,20,20});
        require(a.converged&&b.converged&&Math.abs(a.logLikelihood-b.logLikelihood)<1e-8,"fixed-precision equivalence");
        require(b.proportions[2]==0,"inactive category");
        DirichletMultinomial.FitResult h=DirichletMultinomial.fitOneGroup(x,new double[]{12,12,60,60});
        require(h.converged&&Double.isFinite(h.logLikelihood),"heterogeneous likelihood");
        System.out.printf(Locale.ROOT,"HETERO_FIT\t%.12g\t%.12g\t%.12g%n",h.proportions[0],h.proportions[1],h.logLikelihood);
        Random rng=new Random(7621);int n=40000,d=100;double mean=0,ss=0;double[] p={.2,.3,.5,0};
        for(int i=0;i<n;i++){int[] r=ModeratedDmBootstrap.sample(d,p,12,rng);require(Arrays.stream(r).sum()==d&&r[3]==0,"DM totals and structural zero");double v=r[0]/(double)d;mean+=v/n;ss+=v*v/n;}
        double expected=.2*.8*(100+12)/(100*13.0);
        require(Math.abs(mean-.2)<.0025&&Math.abs(ss-mean*mean-expected)<.0007,"DM analytical moments");
        ModeratedDmBootstrap.Prior prior=new ModeratedDmBootstrap.Prior(.05,.12);
        int[][] bins={{0},{1}};int[][] all={{0},{1},{2}};
        ModeratedDmBootstrap.Result t=ModeratedDmBootstrap.test(x,g,bins,prior,199,421,2);
        ModeratedDmBootstrap.Result u=ModeratedDmBootstrap.test(x,g,bins,prior,199,421,2);
        require(Double.isFinite(t.p)&&t.p==u.p&&t.draws==u.draws&&t.exceedances==u.exceedances,"seeded bootstrap");
        require(t.p>=1.0/200&&t.p<=1,"Monte Carlo resolution");
        ModeratedDmBootstrap.Result v=ModeratedDmBootstrap.test(x,g,all,prior,199,421,2);
        require(Math.abs(t.lr-v.lr)<1e-8,"empty category LR equivalence");
        int[][] boundary={{100,0},{100,0},{0,100},{0,100}};
        require(Double.isFinite(ModeratedDmBootstrap.test(boundary,g,bins,prior,99,422,2).p),"complete switch");
        int[][] mixed={{40,30,20,10},{45,25,10,20},{10,20,25,45},{15,25,20,40}};
        for(int[][] partition:new int[][][]{{{0},{1,2,3}},{{0},{1}},{{0,1},{2,3}},{{3},{0,1,2}}}){
            ModeratedDmBootstrap.Result m=ModeratedDmBootstrap.test(mixed,g,partition,prior,99,99,2);
            require(Double.isFinite(m.p),"marginal/conditional fit");
            double[] phi=ModeratedDmBootstrap.precision(mixed,g,prior);
            require(m.phi0==phi[0]&&m.phi1==phi[1],"shared parent precision");
        }
        require(Double.isNaN(ModeratedDmBootstrap.test(new int[][]{{0,0},{1,1},{2,3},{4,2}},g,bins,prior,99,42,2).p),"missing sample");
        try{ModeratedDmBootstrap.test(x,g,new int[][]{{0,1},{1}},prior,99,42,2);throw new AssertionError("overlap accepted");}catch(IllegalArgumentException expectedException){}
        List<int[][]> train=new ArrayList<>();for(int i=0;i<100;i++)train.add(new int[][]{ModeratedDmBootstrap.sample(150,new double[]{.4,.6},20,rng),ModeratedDmBootstrap.sample(150,new double[]{.4,.6},20,rng),ModeratedDmBootstrap.sample(150,new double[]{.4,.6},5,rng),ModeratedDmBootstrap.sample(150,new double[]{.4,.6},5,rng)});
        ModeratedDmBootstrap.Prior pr=ModeratedDmBootstrap.train(train,g);require(pr.rho1>pr.rho0,"condition-specific training prior");
        System.out.println("PASS: heterogeneous fit, DM moments, inactive/complete-switch, reproducibility, marginal/conditional shared precision, missing inputs, disjoint bins, training");
    }
    public static void main(String[] args){run();}
}
