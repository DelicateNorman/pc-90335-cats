# Recycling the failed cat amplifier

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal contributions. Physics Commons PC-90335(b), 18 December 2026.

For real $\alpha\ne0$ put $\beta=\sqrt2\alpha$. Write $v$ for the vacuum ket, $c,d$ for the normalized even and odd cats at $\alpha$, and $b$ for the normalized even cat at $\beta$. The question [1] asks for the asymptotic rate $R$ of $c\to b$ under deterministic passive linear optics with classical ancillas, destructive measurements and feed-forward. We use only vacuum ancillas. In particular a projection onto a cat is an allowed measurement on a destroyed mode. No cat ancilla is needed.

## Result

Set
$$
 x=\alpha^2,\quad t=\tanh x,\quad l=\operatorname{sech}x,\quad h=\operatorname{sech}(2x),
 \qquad G=1+t^2,\quad H=1-h,\quad D=6+h,\quad L=l(2-l).
$$
Thus $0<l,h,t<1$, $G=2-l^2$, $h=l^2/G$, $GH=2t^2$. Define
$$
 F=\frac{2t^2}{8-h(2-l)},\qquad
 a_*=\frac{(1+l)^2}{3+l},\qquad b_*=\frac{4l}{3+l},
 \qquad P=\frac{G(1-l)(2/3+a_*)}{D+H b_*-L a_*}.
$$

**Theorem.** For every such amplitude,
$$
 R\ \ge\ \max(F,P)\ >\
 \max\left\{\frac{t^2}{4},\ \frac{G(1-l)}{D}\right\}.
$$
Section 5 optimizes the second construction, giving $R\ge\max(F,Y_*)$ with $Y_*\ge P$. Each strict subrate has exponentially small trace-norm error.

The comparison is with Ferrari, Lami, Theurer and Plenio [2, Prop. 48] and Titov [3, §3]. At amplitude 1 our full-port test improves the larger of their bounds from $0.14500641\ldots$ to $0.15182626\ldots$. At amplitude 2 the explicit three-effect test improves $0.32087581\ldots$ to $0.32622919\ldots$. We do not settle the optimal rate or the existence of its high-amplitude limit.

The first idea is to keep the port opposite a failed test: it contains the desired cat plus vacuum, and a new split can remove that vacuum while recovering a source state. The second is to decide from a tap which port to sacrifice. We optimize that decision taking account of the yield of the returned states.

\newpage

# 1. Common optical identities

Let $C_\eta(z)=(|z\rangle+\eta|-z\rangle)/\sqrt{2(1+\eta e^{-2z^2})}$ for real $z\ne0$ and $\eta=\pm1$. Thus $c=C_+(\alpha), d=C_-(\alpha), b=C_+(\beta)$. The vacuum overlaps with $c,b,d$ are $\sqrt l,\sqrt h,0$. We use the real balanced splitter sending coherent amplitudes $(z,w)$ to $((z+w)/\sqrt2,(z-w)/\sqrt2)$. Pair only inputs with the same parity $\eta$. Writing tensor products by juxtaposition, one obtains
$$
 C_\eta(\alpha) C_\eta(\alpha)\longmapsto
 \sqrt{\gamma_\eta}(bv+\eta vb),\qquad
 \gamma_+=G/4,\quad \gamma_-=\gamma_+/t^2 .
 \tag{1}
$$
Indeed the aligned signs in the four-term expansion give $bv$, and opposite signs give $\eta vb$. The squared coefficient is
$(1+e^{-4x})/[2(1+\eta e^{-2x})^2]$; equivalently $2\gamma_\eta(1+\eta h)=1$.

Splitting $b$ with vacuum gives
$$
 bv\longmapsto A cc+B dd,\qquad
 A=1/\sqrt G,\quad B=t/\sqrt G,
 \tag{2}
$$
by adding $|\alpha,\alpha\rangle$ and $|-\alpha,-\alpha\rangle$. In particular $\gamma_+A^2=1/4$ and $\gamma_+B^2=t^2/4$.

## Removing a vacuum component

An unnormalized ket $u b+w v$ can be used even when the vacuum coefficient is unknown. Split it with vacuum. On one output measure the orthogonal directions
$$
 d,\qquad f=\frac{c-\sqrt l\,v}{\sqrt{1-l}},
$$
completing the measurement on the remaining space. The measured mode is destroyed. Both directions kill vacuum. By (2) we return $d$ with weight $|u|^2B^2$ or $c$ with weight $|u|^2 A^2(1-l)$ in the other mode. Discard the remaining outcome. These are unconditional weights if the ket already includes its branch amplitude. In particular $f$ and the unmodified even cat $c$ do different jobs.

All tests below are complete local POVMs: the complement of the indicated directions is included. When the output before a measurement is entangled, a rank-one effect $|\xi\rangle\langle\xi|$ gives the unnormalized contraction by $\langle\xi|$ on the retained modes. This also holds for a subnormalized $\xi$.

\newpage

# 2. From pairs to a deterministic rate

As in [3], a pair of type $\eta$ gives one target with probability $p_\eta$, a single reusable input with probability $r_{\eta,+}$ or $r_{\eta,-}$, or nothing. Write $p,r_+,r_-$ for the row at $\eta=+$. In our rules the entire **three-entry** row at $\eta=-$ is $1/t^2$ times the row at $+$. This concerns the useful outcomes only. In particular it does not apply to the discarded mass.

Associate values $y_\eta$ to the two types by
$$
 2y_\eta=p_\eta+r_{\eta,+} y_++r_{\eta,-}y_- .
$$
The right side divided by two contracts in the maximum norm by at most $1/2$ and maps $[0,1/2]^2$ to itself. The unique fixed point obeys
$$
 y_-=y_+/t^2,\qquad
 y_+=\frac{p}{2-r_+-r_-/t^2}.
 \tag{3}
$$
Here $r_++r_-/t^2\le(r_++r_-)/t^2\le1$ by the negative-parity row. We keep two bins and do not require a free change of parity.

## A finite block guarantee

Start with $k$ even cats. Process any two equal-parity inputs whenever possible, retaining exact targets and routing the returns to the correct bins. Conditioned on the outcomes so far all stored modes are in product states. There are at most $k$ steps, since each step removes at least one active input. Keep a score equal to the number of targets plus the sum of the values of remaining inputs. It starts at $k y_+$, and is a martingale by (3) and the two value equations. Given the past, its next increment lies in an interval of length at most one, since it is a known debit plus one of $0,1,y_+,y_-$. Pad with zero increments after stopping.

At most one input of each type remains, worth together at most one. For $m=\lfloor R'k\rfloor$ with $R'<y_+$, the shortage probability is at most
$$
 \exp\left(-2(ky_+-m-1)_+^2/k\right).
 \tag{4}
$$
Indeed a centered increment in an interval of length one has conditional log moment generating function at most $s^2/8$: the second derivative is a tilted variance bounded by $1/4$, and the value and slope at zero vanish. Iterate and optimize the lower-tail exponential bound. On shortage prepare a full vacuum block. Otherwise keep $m$ targets and discard any surplus. This is trace preserving, and the trace-norm error is at most twice (4). Taking the supremum of the strict subrates proves $R\ge y_+$.

\newpage

# 3. A full-port test with recovery

Apply (1), then measure the second port in the orthogonal directions
$$
 \frac{v-\sqrt h\, b}{\sqrt{1-h}},\qquad b .
$$
The first gives the exact target in port one, as in the test of [2]. The second gives the unnormalized ket $\sqrt{\gamma_\eta}(\sqrt h\, b+\eta v)$ there. Apply the vacuum removal of Section 1 in this case. No term proportional to $\eta$ survives the successful return tests. Thus the factor between the two parity rows is exactly the one required in Section 2. The even row is
$$
 p=\gamma_+(1-h)=t^2/2,\qquad
 r_+=h(1-l)/4,\qquad r_-=ht^2/4.
$$
Equation (3) gives $F$. Since $h(2-l)>0$, this strictly beats $t^2/4$ for every finite nonzero amplitude. As $x\downarrow0$, $F\sim2x^2/7$; the previous expression is asymptotic to $x^2/4$. The zero-amplitude case itself is excluded.

# 4. A tap with three even outcomes

Apply (1) and split its second port with vacuum into a tap and reserve using (2). In the order first port, tap, reserve, the state is
$$
 \sqrt{\gamma_\eta}\,[bvv+\eta v(A cc+B dd)] .
$$
The tap is measured destructively. Its odd outcome $d$ leaves an odd input in reserve. On its occupied even space use the orthonormal basis
$$
 q=\frac{v-\sqrt l\,c}{\sqrt{1-l}},\qquad c,
 \qquad v=\sqrt{1-l}\,q+\sqrt l\,c.
$$
The following three effects sum to the identity on that plane:
$$
 P_0=r|q\rangle\langle q|,\quad T,\quad R_0=I-P_0-T,\qquad
 0\le r\le1,\quad 0\le T\le I-P_0 .
$$
Resolve $T,R_0$ into rank-one effects and use the indicated rule for each piece. Define $a=\langle v|T|v\rangle$, $b_0=\langle c|T|c\rangle$. The settings are common to both parities.

**Immediate success ($P_0$).** This leaves $b$ in port one. Its probability is $\gamma_\eta r(1-l)$.

**Return ($R_0$).** Test port one for the orthogonal complement of $b$. On passing, only the second term of (1) survives, and the reserve is $c$. The total probability is $\gamma_\eta A^2(1-b_0)(1-h)$. Discard on failure.

\newpage

**Try for a target, then salvage ($T$).** For a piece $|\xi\rangle\langle\xi|$ write $i=\langle\xi|v\rangle,\ j=\langle\xi|c\rangle$. The unnormalized remaining state is
$$
 \sqrt{\gamma_\eta}\,(i\,bv+\eta A j\,vc).
$$
Test the reserve in the basis $q,c$. Outcome $q$ leaves $b$ in port one with probability weight $\gamma_\eta |i|^2(1-l)$. Outcome $c$ leaves $\sqrt{\gamma_\eta}(i\sqrt l\, b+\eta A j\,v)$ there. Use Section 1 to return one input if possible. The two returns have weights $\gamma_\eta |i|^2l A^2(1-l)$ and $\gamma_\eta |i|^2l B^2$.

Summing over the pieces and including the odd tap gives the same row factor $t^{-2}$ and
$$
 \begin{aligned}
 4p &=G(1-l)(r+a),\\
 4r_+ &=(1-b_0)H+la(1-l),\qquad
 4r_- =t^2(1+la).
 \end{aligned}
$$
In particular the destructive measurement on port one in the return branch is **not** made in the try branch. Equation (3) gives
$$
 Y(r,T)=\frac{G(1-l)(r+a)}{D+H b_0-L a}.
 \tag{5}
$$
The denominator is at least five. Taking $r=1,T=0$ recovers Titov's rule [3].

## An explicit improvement

Choose $r=2/3$ and take $T$ to be the outer product of
$$
 \xi=\frac{\sqrt{1-l}\,q+2\sqrt l\,c}{\sqrt{3+l}} .
$$
Indeed $(I-P_0)^{-1/2}\xi$ has squared norm $[3(1-l)+4l]/(3+l)=1$, so $T\le I-P_0$. The two expectations of $T$ are exactly $a_*,b_*$. This gives $P$. To beat $G(1-l)/D$ it suffices that
$$
 D(a_*-1/3)+L a_*>H b_* .
$$
Here $a_*-1/3=l(5+3l)/(3(3+l))$, so the first term alone is at least $10l/(3+l)$ while $H b_*<4l/(3+l)$. Together with Section 3 this proves strict improvement over the previous maximum, regardless of which old construction is better.

At high amplitude, expanding (5) gives $P=1/3-5l/27+O(l^2)$, whereas the old recycling expression gives $1/3-l/3+O(l^2)$. These expansions describe achievable bounds, not an expansion of the unknown optimum.

\newpage

# 5. Optimizing the tap measurement

Here we optimize only (5) with the fixed branch rules of Section 4. Let $Y_*=\max_{r,T}Y(r,T)$ on its compact feasible set. It belongs to $(0,1/2]$. For a trial value $0<y\le1/2$ maximize the numerator minus $y$ times the denominator. This maximum is strictly decreasing in $y$ since the denominator is at least five. Its unique zero is $Y_*$. Put
$$
 A_y=G(1-l)+yL,\qquad B_y=yH,\qquad z=(1-r)(1-l).
$$
Here $0<A_y<G$, since $G-A_y=l[G-y(2-l)]>0$. In the basis $q,c$, write $S=\operatorname{diag}(\sqrt{1-r},1)$. Every admissible $T$ has the form $S M S$ with $0\le M\le I$, including $r=1$ by restricting to the range. The expression to maximize is
$$
 G(1-l-z)-yD+
 \operatorname{Tr}\left[M\left(A_y \binom{\sqrt z}{\sqrt l}
             (\sqrt z,\sqrt l)-B_y|c\rangle\langle c|\right)\right].
$$
In the eigenbasis of the matrix inside, choose $M$ to be its positive spectral projection. The determinant is $-A_y B_y z\le0$, so the maximum trace term is the larger eigenvalue $w\ge0$. As $z$ runs from zero to $1-l$, it runs over
$$
 \left[(A_y l-B_y)_+,\quad
 \frac{A_y-B_y+\sqrt{(A_y-B_y)^2+4 A_y B_y(1-l)}}2\right].
$$
Indeed the characteristic equation gives
$$
 z=\frac w{A_y}-\frac{lw}{w+B_y}.
$$
This inverse is increasing: its derivative $1/A_y-lB_y/(w+B_y)^2$ is nonnegative at the lower endpoint and strictly positive in the interior.

Substitution leaves the strictly concave function
$$
 G(1-l)-yD + (1-G/A_y)w + Gl\,w/(w+B_y).
 \tag{6}
$$
Its maximizer is $\sqrt{Gl B_y/(G/A_y-1)}-B_y$ clipped to the displayed interval. Thus (6) at that point gives a scalar sign test for $Y_*-y$. It also specifies the measurement via the inverse above. Even a strictly positive test at a lower trial value gives a measurement with yield exceeding the trial value. No numerical search is required to establish the theorem.

\newpage

# 6. Checks and scope

The following values are rounded **down** with an error smaller than $10^{-8}$ in each formula. The old columns are [2] and [3]. Use the larger of $F$ and $Y_*$ as a lower bound.

| $\alpha$ | [2] | [3] | Full $F$ | Explicit $P$ | Optimized $Y_*$ |
|---:|---:|---:|---:|---:|---:|
| 0.2 | 0.00039957 | 0.00011444 | 0.00045649 | 0.00022232 | 0.00026677 |
| 0.5 | 0.01499628 | 0.00468769 | 0.01693019 | 0.00881401 | 0.01054213 |
| 1 | 0.14500641 | 0.08874893 | 0.15182626 | 0.12790825 | 0.14247892 |
| 1.1 | 0.17500814 | 0.12449500 | 0.18079952 | 0.16782826 | 0.18129399 |
| 1.2 | 0.19967390 | 0.16225280 | 0.20410346 | 0.20560710 | 0.21481754 |
| 1.5 | 0.23913377 | 0.25715319 | 0.24032937 | 0.28451121 | 0.28551255 |
| 2 | 0.24966476 | 0.32087581 | 0.24970587 | 0.32622919 | 0.32623470 |
| 3 | 0.24999998 | 0.33325104 | 0.24999998 | 0.33328761 | 0.33328761 |

The accompanying **coherent.py** starts with the four coherent input terms, applies the splitter maps, contracts the measured bras and uses the coherent Gram kernel. It checks both parities, every useful branch, conditional fidelity, and the fixed point. It rejects a control that fails to remove the vacuum component. **table.py** uses 192-bit balls and a bracket of width $2^{-40}$ for the zero of (6). **audit.py** checks the algebra and the optimization independently. See the repository README for commands. These diagnostics do not assume any truncation of the physical states and are not needed for the strict symbolic inequalities.

All limits in Section 2 take block length to infinity at fixed amplitude and fixed apparatus. Negative real amplitudes give the same even state and at most an overall sign on the odd state. The procedure does not treat opposite parities as interchangeable. The finite-amplitude gain tends to zero at large amplitude and gives no upper bound on unrestricted protocols.

## Sources

1. Q. Qian, [Physics Commons proposal #3033](https://github.com/OpenRSI-Foundation/physics-commons/issues/3033), [PC-90335](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90335), part (b), allowed instruments and rate definition.
2. G. Ferrari, L. Lami, T. Theurer and M. B. Plenio, [Asymptotic State Transformations of Continuous Variable Resources](https://arxiv.org/abs/2010.00044), Proposition 48, especially (91)–(92): the full-port success test and its rate without recovery.
3. D. Titov, [submission #3298](https://github.com/OpenRSI-Foundation/physics-commons/issues/3298), [proof at 8ad42b7](https://github.com/DTitovAI/physics-commons-research/blob/8ad42b750acf8b2bf045ca875532c0deae22ebd3/pc-90335-optical-recycling/proof.md), Section 3: pairing, the half tap and separate parity returns. We use these ingredients and add salvage of the failed target test, a three-outcome optimization and a finite-block estimate.
