# 417　短い区間での小導手の指標の合計

**補題417。** 第416章の各範囲で、固定の十分小さい $\kappa=\kappa(\varepsilon)>0$ を取れる。
$$
 \begin{split}
 N&=(H/L)(1+O(1/L)),\\
 c_\chi&=N^{-1}\sum_{y\in\mathcal Y}\overline{\chi(y)},\\
 \sum_{1<d\le X^\kappa}\sum_{\chi\bmod d}^{*}|c_\chi|&\ll1,\\
 \sum_{1<d\le\exp(v^3)}\sum_{\substack{\chi\bmod d\\\chi\ne\chi^\circ}}^{*}
                 |c_\chi|&\ll\exp(-L^{1/6}).
 \end{split}                                                    \tag{1916}
$$
星は原始指標を表す。例外は高々一個で実原始指標。ある場合はその導手が任意の固定 $A$ について最終的に $L^A$ より大きいとできる。実例外零点の新しい排除結果は使わない。

## 417.1　零点の和

二範囲に対し順に $a=1,2$ と置く。$1-13a/30<\theta<1-13a/30+\varepsilon$ を固定し、上端は $1$ 未満とする。$Q=X^\kappa,\ T_0=X^{1-\theta+5\kappa}$。導手 1 を含む $d\le Q$ の全原始指標で、$|\Im\rho|\le T_0$ の非自明零点に対し $u=1-\Re\rho$ とする。ある固定 $u_0,\lambda>0$ で
$$
 \sum_{u\ge u_0}X^{-au}\ll X^{-\lambda},\qquad
 \sum_{u<u_0}X^{-u}\ll 1,\qquad
 \sum_{\substack{u<u_0,\ d\le\exp(v^3)\\\chi\ne\chi^\circ}}
                          X^{-u}\ll \exp(-2L^{1/6}).           \tag{1917}
$$
$\kappa$ は $\lambda/100$ 未満でよい。

実際、第37.2節と同じく [Pintz, Corollary 2, (2.17)](https://arxiv.org/html/1804.05552v1) の $e=1/20$ を使い、$u_0$ を $0<u_0< e^3$ に固定する。$0<h\le u_0$ のとき $u\le h$ の零点数は重複込みで
$$
  \ll (1+hL)(Q^6T_0^{2e})^{(1+e)h}\ll(1+hL)X^{h/5}.
$$
導手 1 は必要ならゼータの密度定理を別に使う。例えば $1-\sigma$ が十分小さければ Vinogradov の $N(\sigma,t)\ll t^{C(1-\sigma)^{3/2}}\log^A t$ と零点のない領域の組合せで同じ上界でよい。$1/L$ 刻みの和から第二式が出る。第三式は (167) とゼータの Vinogradov–Korobov 領域により $uL\gg L^{1/4}/v^{3/4}$ を使う。実零点については Landau–Page で $u\ll v^{-3}$ に高々一個の例外しかなく、$uL\ge L^{1/5}$ のものは例外にしなくてよい。Siegel の定理により残る場合の導手は主張のようになる。

$u_0\le h<1/2$ には [Chen–Gupta–Li, Theorem 1.2](https://arxiv.org/html/2507.08296v2) の最後を使う。全ての $d\le Q$ は $T_0$-smooth。導手 1 には [Guth–Maynard](https://arxiv.org/abs/2405.20552) でよい。第25章 (212) と同じく $u\le h$ の個数を
$$
              \ll Q(QT_0)^{30h/13+o(1)}
$$
で抑える。$30(1-\theta)/13<a$ で $h\ge u_0$ が固定の正数以上だから、十分細かい固定格子へ上に丸めても $X^{(a-\lambda_1)h}$ 以下にできる。$\lambda_1$ は十分小さい $\kappa$ には依存しない。$h\ge1/2$ および丸めの最上端には自明な $O(Q^2T_0 L)$ でよい。従って第一式も出る。古典的な $12/5$ を用いれば、閾値を $7/12,\ 1/6$ とした版になる。

## 417.2　連続な和を同じ全ての長さで使う

$\chi$ の共役を含め同じ族なので以下は $\chi$ の和で示す。$w=x-1/2$ とする。$[w-h,w]$ の両端が半整数、$0\le h\le H$ のとき、打切り明示公式より
$$
 \sum_{w-h<y\le w}\Lambda(y)\chi(y)
 =1_{d=1}h-\int_{w-h}^w\sum_\rho t^{\rho-1}\,dt
          +O((1+X/T_0)L^C).                                  \tag{1918}
$$
端ごとの式で $s=0$ 付近の項を扱う場合は、実零点 $\beta$ が 0 に近いときの $(t^\beta-1)/\beta$ を残すか、半整数二端の差を Perron 積分に入れてから動かす。端に依存しない定数は消える。非自明零点は両端で同じ高さを使う。高さを $O(1)$ 調整したときも $O(L)$ 個、各 $O(X/T_0)$ の誤差でよい。素数冪の除去は一指標あたり $O((1+H/\sqrt X)L^2)$ で済む。以上の誤差は $Q^2$ 個を合わせて $O(H X^{-\kappa})$ 以下。

$u<u_0$ の項は各零点で絶対値 $O(H X^{-u})$。$a=1$ なら残りにも同じ上界で足りる。$a=2$ では
$$
 F_\chi(t)=\sum_{u\ge u_0} t^{\rho-1},\qquad
 \frac1X\int_{X/3}^{2X}\left(\sum_\chi |F_\chi(t)|\right)^2dt
                    \ll Q^2 L^C X^{-\lambda}.
                                                               \tag{1919}
$$
実際、同一指標で二乗を展開すれば積分は正規化後
$O(X^{-u-u'}/(1+|\Im\rho-\Im\rho'|))$。高さ単位幅の零点数 $O(L)$、積を二つの二乗の和で割る不等式と (1917) の第一式を使い、指標間で Cauchy を取る。

$H$ を二進区間 $H'\le H<2H'$ にまとめる。(1919) の被積分関数を $[X/3,2X]$ の外で 0 に延長し、$[w-2H',w]$ 上の平均を整数 $x$ で足す。各点を覆う回数は $O(H')$ だから、$O(X^{1-c})$ 個を除く全ての $x$ で、全ての二進幅でこの平均が $O(X^{-2\kappa})$ となる。Cauchy で $0\le h\le H$ の全てについて $\sum_\chi|\int_{w-h}^w F_\chi|\ll H X^{-\kappa}$ が同時に出る。

これで、全ての $h\le H$ での $\log y$ 付き素数和に所要の絶対上界が出た。部分和分の際も、上の証明は指標別最大値の和を抑えている。$1/\log y$ を掛け、主項を $\int_{w-H}^w dt/\log t$ として最後に $N$ で割れば (1916) となる。$\square$
