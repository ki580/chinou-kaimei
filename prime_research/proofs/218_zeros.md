# 218　ゼータ零点側に移すと何が残るか

前章の証明は素数対の個数を直接数えなかった。同じ試験関数を使うと、ゼータ関数の零点統計にも帰結がある。以下の**複素数の零点差を使う**定義が重要である。

$\rho,\rho'$ は Riemann ゼータ関数の非自明零点、重複度を含める。$\gamma=\Im\rho$ と書く。$X=T^\alpha$ として
$$
 F^*_T(\alpha)=\left(\frac{T\log T}{2\pi}\right)^{-1}
 \sum_{0<\gamma,\gamma'\le T}X^{\rho-\rho'}\,\frac{4}{4-(\rho-\rho')^2}.
 \tag{1254}
$$
RH を仮定すれば通常の Montgomery の $F_T(\alpha)$ に等しい。RH を仮定しなければ虚部だけの統計量とは違う。

**定理218.** 十分大きな $T$ に対し一様に
$$
 F_T^*(\alpha)\ge .5000018\,\alpha
 \qquad (1\le\alpha\le 1+5\cdot10^{-10}).
 \tag{1255}
$$
(1254) の定義では無条件。虚部だけの通常の $F_T$ に対する同じ結果は RH の下で成り立つ。

## 218.1　明示公式を内部だけで使う

Baluyot–Goldston–Suriajaya–Turnage-Butterbaugh, [An unconditional Montgomery Theorem for Pair Correlation of Zeros of the Riemann Zeta Function](https://arxiv.org/abs/2306.04799v1), (2.2),(2.6) を使う。$K_X(t)$ を
$$
 K_X(t)=\sum_{0<\gamma\le T}\frac{2 X^{\rho-1/2-it}}{1-(\rho-1/2-it)^2}
$$
とすれば、(2.6) は
$$
 T\log T\ F_T^*(\alpha)=\int_{\mathbb R}|K_X(t)|^2\,dt .
$$
$0\le\Psi\le1$ は $(0,1)$ 内にコンパクトな台を持つ滑らかな固定関数とする。$t/T$ がその台にある範囲だけを残す。$0<\gamma\le T$ 以外の零点は $|t-\gamma|\gg_\Psi T$ なので、単位区間の零点数 $O(\log(2+|\gamma|))$ を使うと総寄与の絶対値は $O_\Psi(X^{1/2}\log T/T)$。従って (2.2) により、この範囲で
$$
 -K_X(t)=D(t)+O_\Psi(X^{-.48}),\qquad
 D(t)=X^{-1/2}\sum_{n\ge1}\Lambda(n) f(n/X)n^{-it},\quad
 f(u)=\min(u,1/u)u^{-1/2}.
 \tag{1256}
$$
両端の誤差を全時間で上から評価する必要はない。

## 218.2　下から試す

$b(u)=\chi(u)f(u)$ とし、$\chi$ は $(0,\infty)\setminus\{1\}$ 内にコンパクトな台を持つ滑らかな固定関数、$0\le\chi\le1$。第217章の $B=B_m$ を用い
$$
 V(t)=X^{-1/2}\sum_{n\ge1}B(n)b(n/X)n^{-it}.
$$
第214–217章の評価は $g$ の台を正の実軸の任意の固定コンパクト集合にしても同じである。具体的には $n\asymp X$ の定数だけ変わり、Heath-Brown の分解で $3X$ を $C X$ とし、$C$ を固定する。部分区間についても (1235),(1241) の $Y\asymp X$ の範囲が変わるだけである。

$t$ に対する平均を $\langle Z\rangle=\int Z(t)\Psi(t/T)\,dt/T$ と書く。示すのは
$$
 \begin{aligned}
 \langle D\overline V\rangle
  &=\left(\int\Psi\right)\left(\int fb\right)
    \sum_{r\le Z}^{\flat}\frac{m(r)}{\varphi(r)}+o(1),\\
 \langle |V|^2\rangle
  &=\left(\int\Psi\right)\left(\int b^2\right)
    \sum_{r\le Z}^{\flat}\frac{m(r)^2}{\varphi(r)}+o(1).
 \end{aligned}
 \tag{1257}
$$
積を開くと、$n,n+k$ に対する積分因子は
$\widehat\Psi(T\log(n/(n+k))/(2\pi))$ である。少なくとも片方は $X$ の定数倍の範囲にあり、もう片方の範囲もその少し広い範囲に制限できる。範囲外では任意次数の減衰と $\sum_n \Lambda(n) f(n/X)\ll X L$ による。$|k|>X^{10^{-9}}$ でも $T|k|/X\ge X^{5\cdot10^{-10}}$ であり、同様に任意の冪を節約できる。残りで $u=n/X$ に関する因子
$$
 f(u)b(u+k/X)\widehat\Psi\left(\frac{T}{2\pi}\log\frac u{u+k/X}\right)
$$
および $f$ を $b$ にしたものは任意の固定階まで一様に滑らかである。台が $1$ から離れ、変換の引数の各導関数が $O_j(T|k|/X)$、引数自体の絶対値が $|k|>0$ で $\asymp T|k|/X$ だからである。(1242),(1243) により $k\ne0$ の項は合計 $o(1)$。素数冪の費用は $O(X^{-1/2+10^{-9}+o(1)})$ である。$k=0$ には第215.3節の評価を使い (1257) を得る。

(1257) より $\langle |V|^2\rangle\ll L$。$|K_X|^2\ge 2\Re(-K_X\overline V)-|V|^2$ と (1256) で
$$
 F_T^*(\alpha)\log T
 \ge L J_X\left(\int\Psi\right)\left(\int fb\right)-o(1)
$$
を得る。ここで $b^2\le fb$ を使った。$\int_0^\infty f^2=1$ なので、$\Psi,\chi$ の選択によって両積分は任意に 1 に近付く。(1253) より (1255) が従う。$\square$

## 218.3　適用範囲

Walker (2021) Theorem 1.7 に記載された Goldston–Gonek–Özlük–Snyder の GRH 下の下界 $3/2-\alpha-o(1)$ を、非常に狭いが固定幅の区間で越える。Walker Theorem 1.10 の強い算術級数仮説の下界はこの区間でさらに大きい。$\alpha=1$ の近くの縮んでいく範囲での漸近値や $\alpha$ 平均の評価との比較ではない。$\alpha>1$ の固定範囲で期待値 1 を証明するにはなお隔たりがある。本章から RH や個々の零点についての結論は出ない。
