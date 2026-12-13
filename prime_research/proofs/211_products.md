# 211　積の平均から大きすぎる重みを除く

密集を求めるときは、良い事象の重み付き確率が $B^{-2}$ 程度しかなくても扱いたい。第198章の (1168) から Markov を使うだけだと、指数の中に $B^2$ が余分に残る。そこで、滑らかに切った重みを積の重ね合わせに戻して、位置ごとの和の偏差を抑える。

## 211.1　主張

第210章の条件で
$$
 \boxed{\quad
 \Pr_W\left\{ W>\exp\left(C_4 e^B(1+\log^+(1/(Bd)))\right)\right\}
 \ll_C B^{-10} .\quad}\tag{1221}
$$
$C_4$ は $C$ だけによる定数である。以下の定数も同様。$B$ は十分大きいとする。

## 211.2　独立な位置での積

第一・第二層を $\mathcal G$ で固定する。第三層に独立な剰余を位置ごとに与えた確率を $P$ とする。$U'_D$ は既に $U_D$ に替え、位置は $I$ に絞る。$X_{sj}=w_{G_s j}Z_j(n+s)$ と置く。$f,g$ を負の側でも滑らかにし、$f(T)=0\ (T\le-t_{\rm top}),\ g(y)=0\ (y\le-1)$ とする。二変数の Fourier 反転から、$P$ の上では
$$
 V=\int_{\mathbb R^2} H(\xi,\eta)P_{\xi,\eta}\,d\xi d\eta,\quad
 P_{\xi,\eta}=\prod_{s\in I}\left(1+\sum_j X_{sj}
     \exp(i\xi t_j/t_{\rm top}+i\eta e^{-B})\right),\quad
 \mathbb E_P|P_{\xi,\eta}|^2=A .\tag{1222}
$$
$H$ は $f(t_{\rm top}x)g(y)$ の変換に定数を含めたもの。各固定 $a\ge0$ に対し $\int|H|(1+|\xi|+|\eta|)^a\ll_a B$。実際、各固定階までの偏導関数の $L^1$ ノルムが $O_a(B)$ である。最後の等号は平均 0 と直交性による。積を全部展開した式は大きな法を含むので、(1222) は**独立な位置の評価だけ**に使う。

$P$ に密度 $|P_{\xi,\eta}|^2/A$ を掛けた確率を $P_{\xi,\eta}^\circ$ と書く。位置は引き続き独立である。次の半径と和を導入する。
$$
 \tau_E=\min(1,\sqrt{Bd}),\qquad \tau_F=1,\qquad
 H_{Gjk}=\sum_{s\in I\cap G}(\tau_G X_{sj})^k,\quad k=1,2 .
$$
$H_{Gjk}$ と変換 $H$ とは添字で区別する。$\tau_G\le1,\ \tau_G h_G\ll_C1$。$\mu_{Gjk}$ は $P^\circ_{0,0}$ での和の**一位置あたり**の期待値とする。$j$ を含む対数区間 $[\ell,\ell+1]$ の番号を $\ell_j$ とする。次を示す。
$$
 \begin{aligned}
  \sum_{G,j,k}(2+\ell_j)^4 |I\cap G|\ |\mu_{Gjk}|&\ll_C e^B,\\
  \mathbb E_P V^2(H_{Gjk}-|I\cap G|\mu_{Gjk})^2
    &\ll_C A B^2 e^{(2-1/6)B}.
 \end{aligned}\tag{1223}
$$
これらは (1214) の常に成り立つ上界だけで示せる。

## 211.3　一位置で六つまでの積

$2\le a\le6$ に対し
$$
 b_{a,j}=|w_{Gj}|\left(\mathbb E_P|Z_j|^a/\beta\right)^{1/a}
 \ll h_G(2+\ell_j)^{C_5}\delta^{-1/a}e^{-\ell_j/a}
$$
である。(1212) を用いた。任意固定 $D'\ge0$ について
$$
 \begin{split}
 \sum_j (2+\ell_j)^{D'} b_{a,j}&\ll_{D'} h_G\delta^{-1/a},\\
 \sum_j (2+\ell_j)^{D'} b_{a,j}(t_j/t_{\rm top}+e^{-B})
     &\ll_{D'} h_G\delta^{-1/a}e^{-B/12} .
 \end{split}\tag{1224}
$$
後者は $e^{\ell_j+1-B}$ を掛けた等比級数で、多項式の費用は $e^{B/12}$ に吸収できる。$a$ 個の積の絶対平均は Hölder で $\beta\prod b_{a,j}$ 以下である。

$P^\circ_{\xi,\eta}$ で一位置の $(\tau_G X_{sj})^k$ の平均を取ると、積の密度により $l=0,1,2$ 個の $X$ がさらに掛かる。分母の $1+u_G$ は 1 以上。$k+l=1$ では平均 0、それ以外は $a=k+l$ とし、(1224) を使い位置全部、添字全部を足すと、$(2+\ell_j)^4$ も含め絶対値の和は
$$
 \ll_C |I\cap G|\beta\,\delta^{-1}\tau_G^k h_G^{k+l}
 \ll_C e^B\qquad(k=1,2,4).
$$
最後は $d_G h_G^2\ll_C1/B$ と $\tau_G h_G\ll_C1$ から出る。$k=4$ は分散評価に使う。$\xi=\eta=0$ なら (1223) の第一式を得た。一般の位相と 0 での一位置の期待値の差を取ると、$l=0$ は消え、$l\ge1$ の追加の添字のうち一つには、位相差から
$$
 (|\xi|+|\eta|)(t_i/t_{\rm top}+e^{-B})
$$
を掛けられる（二つの場合は各々を掛けた上界を足す）。従って (1224) により、和の平均の変化は $O_C((|\xi|+|\eta|)e^{(1-1/12)B})$ である。各和の分散は位置の独立性と $2k$ 次の評価により $O_C(e^B)$。ゆえに
$$
 \mathbb E_{P^\circ_{\xi,\eta}}
 (H_{Gjk}-|I\cap G|\mu_{Gjk})^2
 \ll_C (1+|\xi|+|\eta|)^2 e^{(2-1/6)B}.
$$
(1222) の各項に中心化した和を掛け、$L^2(P)$ で三角不等式を使うと (1223) の第二式が出る。

## 211.4　切った積に戻して整数で評価

$\widetilde H_{Gjk}$ は $I_0\cap G$ 上で
$$
 \sum_{s\in I_0\cap G}
    (U'_{\{s\}})^k\big((\tau_G X_{sj})^k-\mu_{Gjk}\big)
$$
とする。次の観測は全て整数上で非負。
$$
 W\widetilde H_{Gjk}^2,\qquad
 W\binom{R_s}{k_0},\qquad
 R_s=\#\{p\mid P_1:p\mid n+s\},\quad k_0=\lceil v^2\rceil .
$$
前者は $V^2$ に四つまでの挿入であり、第三層の法は $X^{2\rho+4t_{\rm top}}$ 以下。$|\mu_{Gjk}|\le L^{10}$ として十分である。これは一位置の密度の展開と $|w_{Gj}|\le L$、(1212) から直接出る。後者も第二層を高々 $Y^{k_0}$ 倍するだけでよい。第210.2節と同じ移行で、$U'$ は六つまでであり、$U$ に替えると $\widetilde H$ は (1223) の中心化した和になる。第209.3節の挿入誤差を位置数、$w$、$\mu$ の費用で掛けても $O(A L^{-60})$ 以下。二項係数については第一・第二層を固定した時点で $V^2$ の第三層の平均は $2A$ 以下であるから、(1166) と同じ推定を使える。従って
$$
 \mathbb E_W \widetilde H_{Gjk}^2\ll_C B^2 e^{(2-1/6)B},
 \qquad \Pr_W(\exists s\in E\cup F:\ R_s\ge k_0)\ll L^{-10}.
 \tag{1225}
$$

全ての $R_s<k_0$ なら $M k_0<N$ であり、$V$ の全項で $U'=U$、$\widetilde H$ でも同じである。よって実際の整数の $I$ で (1223) の第一式を使える。(1225) の二乗平均と $J_{\rm num}=\#\{j\}=O(B^3)$ により、さらに重み付き確率 $O_C(B^{-10})$ を除いて
$$
 \sum_{G,j,k}(2+\ell_j)^4|H_{Gjk}|\ll_C e^B
$$
である。実際 $\max|\widetilde H_{Gjk}|\le e^B B^{-9}$ を要求してもよい。

複素数 $|z_{Gj}|=\tau_G$ で積
$$
 \prod_{s\in I}\left(1+\sum_j z_{G_s j} X_{sj}\right)
$$
を見る。$|1+w|\le\exp(\Re w+|w|^2/2)$。線形項の和は $\sum_{G,j}|H_{Gj1}|$ 以下。二次項は $\sum_j(2+\ell_j)^{-4}=O(1)$ と Cauchy–Schwarz で $\ll\sum_{G,j}(2+\ell_j)^4 H_{Gj2}$。よって積の絶対値は $\exp(O_C(e^B))$ 以下。整数上の $V$ は全次数 $M$ までのこの多項式の係数を $c(T,k)$ 倍して足したもので、$T,k$ は各単項式で一定である。多重 Cauchy の係数評価で
$$
 |V|\le (M+1)^{2J_{\rm num}}\tau_E^{-M}\exp(O_C(e^B)).
$$
$\log(M+1)=O_C(B)$ なので (1221) が示された。$\square$
