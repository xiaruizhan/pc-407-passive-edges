# The endpoint of the registered certificate

We use the positive-$y$ half-space convention of the [Physics Commons PC-407 task](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-000407/tests/verifier). The verifier version is identified in the [main README](../README.md). Let $P=2^{20}$ and $u=\tan(k_x/2)$. The certificate in [witness.json](../submission/witness.json) reaches
$$
 U=795584/P=0.75872802734375.
$$
This is the maximum score of this version of the registered concentric-disk test. The larger value $795594/P$ is the maximum grid endpoint allowed by the actual pole conditions. Both assertions refer to the branch issuing from the slow pole. An improved enclosure method could use the extra ten ticks.

## The physical limit

Use the [half-space proof](LATTICE.md) with $z\mapsto-\bar z$. The slope is strictly negative out to the end of localization. The contraction selects the unique continuation of the slow root. [optimal.py](optimal.py) evaluates its real part by directed integer intervals. At $795594/P$ the margin $1+\Re z$ exceeds $158\times 10^{-9}$, and at $795595/P$ it is below $-173\times10^{-9}$. The branch remains localized, passive, and in the required damping range there. Therefore a score greater than the submitted score must have last tick
$$
 n\in\{795585,\ldots,795594\}.
$$
The strict uniqueness in this argument is along the continued branch. The disk test follows that branch because its initial isolated root is the slow one and at each join the two enclosures share this root. Equivalently, at zero all other roots of the matching polynomial have damping at least one, outside the permitted disks.

## Why the last disk would have to be too small

For the mathematical description of the test write $s=-2u/(1+u^2)$, $c=-2u^2/(1+u^2)$, $p=z-s$, $d=p+7i$, $B=(z+7i)^2+2c$, $K=pd+c^2$ and
$$
 F=BK-d^2-i d c^2/7 .
$$
This is the row-matching polynomial for the registered problem. We use only necessary inequalities for the specified interval test. No files from the task package are reproduced here.

Write $\mu=10^{-6}$. The last cell contains $[(n-1)/P,n/P]$. Denote the slow root at this subinterval's midpoint by $z_m$ and the endpoint root by $z_e$. For all ten cases, [optimal.py](optimal.py) proves
$$
 0<1+\Re z_e<3.15\mu,\qquad
 0<1+\Re z_m<3.32\mu,\qquad
 -.05668<\Im z_e,\Im z_m<-.05666.
$$
Let the last disk have center $Z$ and radius $r$. Its real projection is in the open gap and its inner disk of radius $r/2$ contains $z_e$. Hence
$$
 r<1+\Re Z,\qquad r<6.30\mu,\qquad |Z-z_e|<3.15\mu.
$$
Thus the segment $[Z,z_m]$ lies in the box $[-1.00001,-.99999]+i[-.0567,-.0566]$. Throughout that box and the ten subintervals,
$$
 |\Re F_z|<336,\quad -336<\Im F_z<-330,\qquad
 \Re B<-48,\quad\Im B<-13.8,\quad\Im d>6.9,\quad\Re p<-.036,\quad c<-.7306.
$$
For example $F_z=2(z+7i)K+B(p+d)-2d-i c^2/7$. These bounds follow by substitution with outward rounding in the script. Integrating the complex derivative along the segment at midpoint momentum gives
$$
 |F(u_m,Z)|\ge330\,|Z-z_m|.
$$
The sign of the imaginary part of $F_z$ prevents cancellation of the averaged derivative.

To compare symbols with [LATTICE](LATTICE.md), its $(d,u,\delta,R,L,M)$ here equal $(s,-c,p,d,B,7i d-c^2)$. In particular $s^2+c^2=-2c$ gives $L=B$, and its cleared numerator $Q$ is $7iF$. At $u=0$ the polynomial factors as $(z+7i)^2[z(z+7i)-1]$. Only the slow pole is in the admitted strip. Normalizing the lattice profile by its nonzero first-row second component $f$ gives the registered normalization. This also establishes the connection to the independent contraction computation.

At fixed $u$ the positive-$y$ pole is $-\overline{z_{\rm positive\ x}(u)}$ and the derivative with respect to $u$ multiplies the $k_x$ derivative by $2/(1+u^2)$. In the width argument we restrict the input to the final one-tick subinterval **before** using signs. In particular, squaring a real interval for $\Re p$ or $c$ uses a single sign on that tick. Only the two products in $\Im K$ need independent accumulation there. Inclusion monotonicity transfers the resulting lower bound to the entire final cell.

## An unavoidable width of the residual interval

The registered test bounds the residual at the center by the sum $M$ of the largest absolute real and imaginary interval endpoints. Its Rouché comparison requires
$$
 M < (r/2)D .
$$
Here $D$ is the larger absolute component of the chosen linear coefficient less an upper bound on the derivative deviation in the disk and cell. By the triangle inequality $D$ is at most the maximum absolute component of the actual $F_z(u_m,Z)$, hence $D<336$. This works even for a long last cell whose own midpoint is well outside the last tick.

For a **lower** bound on $M$ use inclusion monotonicity of the natural rectangular interval evaluation on just that last tick. The interval for each of $s,c$ is obtained by dividing the numerator range by the positive denominator range. Around the true midpoint values these ranges contain symmetric intervals of respective radii $a=1.04\mu$, $b=1.25\mu$. The script checks this by exact rational inequalities. A rectangular interval computation retains independent ranges of occurrences of a variable and of real and imaginary parts. For $K$ the real and imaginary ranges therefore contain intervals around their true midpoint values of radii at least
$$
 k_R=2(.036)a-a^2+2(.7306)b-b^2,\qquad
 k_I=7a .
$$
Indeed, the real part contains the variations of $(\Re p)^2$ and $c^2$. The imaginary part uses the two products $\Re p\Im d$ and $\Im p\Re d$, with $|\Im d|+|\Im p|=7$. In $BK$ one may retain the true midpoint value of $B$ and vary the rectangle for $K$. The sum of the two resulting radii is at least $61.8(k_R+k_I)$. The imaginary part of $-d^2$ alone adds at least $13.8a$. For every omitted contribution take its true midpoint value. It follows that
$$
 M\ \ge\ |F(u_m,Z)|+61.8(k_R+k_I)+13.8a
 \ >\ 330|Z-z_m|+580\mu .
$$
This width concerns the interval arithmetic used in this particular proof test. It is larger than the variation of the polynomial with all occurrences correlated.

But the open gap and Rouché inequality require
$$
 M<168r<168(3.32\mu+|Z-z_m|).
$$
Since $168\cdot3.32=557.76<580$, this is impossible, for any choice of center, radius, or preceding subdivision. The verified 198-cell witness attains the upper bound. The argument does not rely on the limit on the number of cells.

The computation uses only the standard library. Run both 'python3 -B research/certificate.py' and 'python3 -B research/optimal.py' from the repository root. Verification of the lower bound on the obtainable score also requires the unmodified registered checker.
