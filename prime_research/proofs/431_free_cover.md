# 431　使う行を後で決めると、オイラー定数が現れる

各 $p$ の割当 $J_p$ は、第308章の証明書そのものには不要である。$T$ 個の陽性の中で、各円周が全目盛に少なくとも一度触れればよい。これを「全目盛の被覆」と呼ぶ。第426章の世界でこの自由がどれだけ効くかを計算する。

**定理431。** $Z_{\rm cov}$ を $N$ 点から $T$ 行への単射で全目盛を被覆するものの数とする。$\gamma$ は Euler 定数。$\epsilon>0$ 固定に対し
$$
 \begin{array}{lll}
 \log N <(\kappa-\epsilon)K
   &\Longrightarrow&\Pr(Z_{\rm cov}>0)=o(1),\\
 \log N >(\kappa+\epsilon)K
   &\Longrightarrow& Z_{\rm cov}/\mathbb E Z_{\rm cov}\to 1
                               \quad\text{確率収束},\\[2pt]
 \kappa=\dfrac{1-\gamma}{2}
   &=& 0.2113921675492\ldots .
 \end{array}                                                   \tag{1969}
$$
$T=P-1$ は変えない。第426章の最善の固定割当でも $1/2$ だった定数が、被覆の自由によってここまで下がる。これは独立な人工世界での定理である。自然数の素数に対する主張は別途証明が要る。

## 431.1　一円周での確率

$q\le T$ 個の目盛を $T$ 回独立一様に引く。全目盛が出る確率を $e^{-D(q,T)}$ とする。$x=q/T\in(0,1)$ に対して
$$
 x=(1-e^{-a})/a,\quad a>0,\quad z=1-e^{-a},\qquad
 d(x)=1-z+(1-x)\log z .                                     \tag{1970}
$$
$a$ は一意。$d(0)=0,\ d(1)=1$ とすれば連続。$x$ が $(0,1)$ のコンパクト部分にあれば一様に
$$
                 D(q,T)=T d(x)+O(\log T).                     \tag{1971}
$$
実際、$V_1,\ldots,V_q$ を独立な平均 $a$ の Poisson 変数をそれぞれ正に条件付けたものとする。$\mathbb E V_j=T/q$。各文字の出現数で分類すると
$$
       e^{-D(q,T)}
       =\frac{T!(e^a-1)^q}{q^T a^T}
                    \Pr\bigg(\sum_{j=1}^q V_j=T\bigg).          \tag{1972}
$$
最後の確率は $\asymp T^{-1/2}$。これは格子局所中心極限定理であり、ここでは次の短い証明で十分である。$V-\mathbb EV$ の特性関数は原点近くで $1-\sigma^2 t^2/2+O(|t|^3)$、分散は正の定数の間。$1,2$ の質量も下から正の定数で抑えられるので $|t|\le\pi$ で絶対値は $e^{-c t^2}$ 以下。Fourier の反転で $q$ 乗を積分し、$t=s/\sqrt q$ に替えると正規密度の原点の値に一様に近づく。Stirling の公式と $x a=z$ が (1971) を与える。

常に $0\le D(q,T)\le f_q(q)\le q$。従って、素数定理を使えば端も含めて
$$
  \frac{\mathcal D}{K T}:=\frac1{KT}\sum_{p\le P} D(p-1,T)
                \longrightarrow\int_0^1d(x)\,dx .
                                                               \tag{1973}
$$
$\mathbb E Z_{\rm cov}=(N)_T e^{-\mathcal D}$。これから小さい $N$ での不可能性は直ちに出る。

## 431.2　積分を閉じた形にする

$z$ は $x$ が 0 から 1 へ動くとき 1 から 0 へ減少する。$x=x(z)=z/(-\log(1-z))$ と書く。部分積分で
$$
 \int_0^1d(x)\,dx=1-\int_0^1x(z)\,dz
                   -\tfrac12\int_0^1\frac{(1-x(z))^2}{z}\,dz .
$$
$t=-\log(1-z)$ と置くと、最初の積分は $\int_0^\infty(e^{-t}-e^{-2t})dt/t=\log2$。二番目は
$$
 \begin{aligned}
 \int_0^\infty\bigg(\frac1{e^t-1}-\frac{2e^{-t}}t+
                         \frac{e^{-t}-e^{-2t}}{t^2}\bigg)\,dt
 &=1+\int_0^\infty\bigg(\frac1{e^t-1}-\frac{e^{-t}}t+
                         2\frac{e^{-2t}-e^{-t}}t\bigg)\,dt\\
 &=1+\gamma-2\log2 .
 \end{aligned}
$$
一行目は最後の項だけを下端を切って部分積分した。Euler 定数の積分表示は、$1+\cdots+1/n$（調和和）と $\log(n+1)$ をそれぞれ $(1-e^{-nt})/(e^t-1)$ と $(1-e^{-nt})e^{-t}/t$ の積分として差を取り、極限を取れば得られる。よって (1973) は厳密に $(1-\gamma)/2$ に収束する。

上側を証明する際、二つの単射が共有する行に何種類の目盛が現れたかによって条件付き確率が変わる。一部の極端な配列のために第二モーメント法の評価が粗くならないよう、次章で複数の部分集合に同時に典型性を課す。
