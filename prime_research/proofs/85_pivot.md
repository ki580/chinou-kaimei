# 85　小さな偏りを多数の倍率で試す

## 85.1　素体の補題

素数 $p$ で $A,D\subset\mathbb F_p$、両者は 0 と非零元を含み、$1\in D$ とする。$DA=\{da:d\in D,a\in A\}$、$kX$ は $k$ 項の和集合。以下の二択がある。
$$
 W=4DA-4DA=\mathbb F_p
 \quad\text{または}\quad
 |W|\ge \tfrac12\sqrt{|D|}\,|A|.
 \tag{653}
$$

**証明。** $R=\{(a-b)/(d-e):a,b\in A,\ d,e\in D,\ d\ne e\}$ とする。$R=\mathbb F_p$ なら、$x$ を一様に採り $a+xd$ の同値な順序対を数える。$m=|A||D|$ とすると平均は $\le m+(m^2-m)/p$。従ってある $x$ で $|A+xD|\ge pm/(p+m-1)$ である。$x=(a-b)/(d-e)$ と書けば
$$
 (d-e)(A+xD)\subset 2DA-2DA .
$$
$m\ge p$ ならこの右辺は $p/2$ より大きく、その差集合が全体。$m<p$ なら $|W|\ge m/2$。

$R\ne\mathbb F_p$ の場合、任意の非零 $a_0\in A$ の加法で全体を巡るので $x_0=(a-b)/(d-e)\in R$、$x=x_0+a_0\notin R$ という組がある。$|A+xD|=m$。$X=2DA-2DA$、$Y=(d-e)a_0 D$、$Z'=(d-e)A$ とすると
$$
 m\le|X+Y|\le |X+Z'||Y-Z'|/|Z'|\le |W|^2/|A|.
$$
二番目は Ruzsa の三角不等式であり、各和の一表示 $(x_1,y_1)$ を選び、和と $z$ を $(x_1+z,y_1-z)$ へ単射にしても分かる。最後は $X+Z'\subset W$ と $|Y-Z'|=|a_0D-A|\le|W|$ による。$\square$

これは和積問題の比集合を使う議論である。積集合が大きくなりにくい場合にも、少数回の足し引きで倍率の数の平方根だけは得られる。

## 85.2　良い法を決める

$P>0$ を後で指定する大きな定数。第83章で $t$ を $\sigma t/20>2(P+4)$ となるように採る。
$$
 D_S=\left\{\sum_{s\in S} c_s 2^s:0\le c_s\le h,\ c_s\in\mathbb Z\right\},
 \qquad D_T\ \text{も同様},\qquad H=(h+1)^t.
 \tag{654}
$$
間隔と (641) によりどちらも $H$ 元で、0 と 1 を含み、最大値は $N$ のある固定冪以下。従って十分大きい固定 $D_*>3$ を採れば $p>N^{D_*}$ でそれぞれ全て異なる。ここから
$$
 \mathcal M_0=\{p\text{ 素数}:N^{D_*}<p\le e^{m_*}\},\qquad Z\le m_*<2Z
$$
とし、$\tau$ は第84章の値を使う。各族 $F$ で
$$
 \begin{array}{ll}
 \mathcal S_F:\ & \#\{i\in F:d_{0,i}(\theta)>N^{-\sigma/3}\}\le\tau n/100,\\
 \mathcal L_F:\ & \#\{i\in F:d_{1,i}(\theta)>N^{-\sigma/4}\}\le\tau n/2 .
 \end{array}
 \tag{655}
$$
これらを満たす周波数 $\theta\bmod 1$ の集合も同じ記号で書く。$0\in S$ なので (644) から $\mathcal S_F\subset\mathcal L_F$ である。法 $r$ を「良」と呼ぶのは、両族のどちらに対しても非零の $w/r\bmod1$ が $\mathcal L_F$ に入らないときである。1 は良、良の約数は良となる。

$\mathcal E$ を、$N^{D_*}<p\le e^{2Z}$ のうち、少なくとも一族で全ての $b\bmod p$ が $\mathcal B_{1,p}(1)$ に入るものとする。$\#\mathcal E\ll N^2$ は (650) による。$\mathcal M=\mathcal M_0\setminus\mathcal E$。$\log r\le C_0 Z\log Z$、$r$ 良、$p\in\mathcal M,p\nmid r$ とし
$$
 A_{p,F}(r)=\{b\bmod p:\exists w\bmod r,\ b/p+w/r\in\mathcal S_F\}.
$$

**補題85.** $r$ について一様に
$$
 \sum_{\substack{p\in\mathcal M,\ p\nmid r\\pr\text{ 不良}}}\frac1p
 +\sum_{\substack{p\in\mathcal M,\ p\nmid r}}\frac{|A_{p,F}(r)|-1}{p}
 \ll N^{-P}.
 \tag{656}
$$

**証明。** $pr$ が不良ならいずれかの族で $\theta=b/p+w/r\in\mathcal L_F$、$b\ne0$ である。$r$ の良性を使った。各 $d\in D_T$ に対し $d b$ は $\mathcal B_{2,p}(r)$ に入る。実際、例外のブロックを除いて (644) から $d_{2,i}(d\theta)\le th N^{-\sigma/4}\le N^{-\sigma/10}$。相異なる $H$ 個を (650) に使い、両族を足して第一の和は $O(N^2/H)$。

$A=A_{p,F}(r),D=D_S$ とし $W=4DA-4DA$ を考える。各 $b\in A$ について一つの $\theta$ を採る。実は一意であり、二つあればその差が非零の $w'/r$ で $\mathcal L_F$ に入ってしまう。$W$ の元にも同じ線形結合で $\theta'=b'/p+w'/r$ を対応させると、$8\tau n/100$ 個以下のブロックを除いて
$$
 d_{1,i}(\theta')\le8th N^{-\sigma/3}\le N^{-\sigma/4}/4 .
$$
従って $W\subset\mathcal B_{1,p}(r)$。同じ $b'$ に異なる $w'$ は対応できない。さらに $b'_1+b'_2=b'_3$ が $W$ 内で成立すれば、対応する $w'$ にも同じ式が成立する。いずれも三つまでの誤差と例外ブロックを足しても $\mathcal L_F$ の条件内なので、$r$ が良であることによる。

$W$ が全体なら、対応は $\mathbb Z/p\to\mathbb Z/r$ の加法準同型だから全て 0 となり、$p\in\mathcal E$ となる。従って $A\ne\{0\}$ のとき (653) により $|A|\le2|\mathcal B_{1,p}(r)|/\sqrt H$。第二の和は (650) から $O(N^2/\sqrt H)$ であり (656) を得る。$\square$

## 85.3　残った係数の総和

$A\subset F$ で $|F\setminus A|\le\tau n/200$ とし、正の奇数 $q$ について
$$
 R_A(q)=\sum_{\substack{a\bmod q\\a/q\notin\mathcal S_F}}K_A(a/q).
$$
任意の固定 $D',C'>0$ に対し
$$
 \sum_{\substack{q\ {\rm 平方自由},\ p\mid q\Rightarrow p\in\mathcal M\\
                  \omega(q)\le C'\log N}}
 \frac{(D')^{\omega(q)}}q R_A(q)
 \ll\exp(-c' N^{\sigma/3}).
 \tag{657}
$$
実際 $a/q\notin\mathcal S_F$ なら $E_A(a/q)\ge(\tau n/200)N^{-2\sigma/3}\gg N^{\sigma/3}$。 (652) で約半数を除き、$\mathcal G_{A'}(q)$ を使う。$D_{A'}\ne0$ なら $|D_{A'}|<2^N$ なので異なる素因数は高々 $N$ 個。従って (651) からこれらの $q$ の重みを足しても $\exp(O(\log^2 N))$ 以下。$D_{A'}=0$ は確率 $\le e^{-cN}$、全ての $q$ の個数と各重みの積は $\exp(O(Z\log N))$ で足りる。$Z\log N=o(N)$ より (657) が従う。

従って良い $q$ では $\mathcal G_A^\circ(q)=R_A(q)$、良い $r$ では
$$
 \mathcal G_A(pr)\le |A_{p,F}(r)|+R_A(pr)
 \tag{658}
$$
であり、第二項は使う測度で平均した後に小さい。分子が指数的に多くても一分子の誤差を単に分子数倍する必要はない。
