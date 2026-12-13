# 80　法の重みを保ったまま大きい素数を加える

第79章で止めた積に対し、法を固定してから残りの篩を見積もると、(523) の約数確率を使えない。ここで小さい総質量を持つ測度のまま (523) を使う。これによって止めたところの総費用が増えるのを防ぐ。

## 80.1　測度版の増加分

第78章の $H,z,\rho$ と (617) の $\mathcal G$ を使う。$\mu$ は奇数の平方自由な整数上の有限非負測度で
$$
 \log r\le Lm\quad(r\in\operatorname{supp}\mu),\qquad
 \mu\{r:v\mid r\}\le Z^{D_1}\frac{D_0^{\omega(v)}}{v}
 \quad(v\text{ 平方自由}),\qquad L\ge1
 \tag{622}
$$
とする。$D_0,D_1\ge1$ は固定。$\lambda_0/2\le\lambda'<\lambda\le\lambda_0$、$\Delta=\lambda-\lambda'$ とする。

**補題80a.** $m\ge Z$、$Lm\le c_1N\Delta$ のとき
$$
 \int\sum_{\substack{e^m<p\le e^{2m}\\p\nmid r}}
 \frac{\mathcal G_\lambda(pr)-\mathcal G_\lambda(r)}p\,d\mu(r)
 \ \ll\ L\sqrt{\frac{Lm}{N\Delta}}\int\mathcal G_{\lambda'}(r)\,d\mu(r)
    + e^{-c m}.
 \tag{623}
$$
ここで $c_1,c>0$ を十分小さくする。$p$ は素数。

**証明。** (594) から変える場所を示す。$M=\lceil C_5 Lm\rceil$ の窓と $t\gg_\delta N/M$ は同じ。(595) は $P_{\lambda'}(H)\ge e^{-O(U\log U)}$、$U\log U=o(m)$ により成立する。分数 $w/r+b/p$、$0\ne b\bmod p$ を
$$
 l\le\Delta \rho((w/r+b/p)z)^2<l+1
$$
で分ける。(614) から重みは $\ll e^{-c_2l} K_{\lambda'}((w/r+b/p)z)$。$\rho$ を実現する $h$ を選び、少なくとも半数の窓で (596) の $B_p(v)$ に $b$ が入る。$v=2(l+1)/(t\Delta)$ である。$b$ を固定して $w$ 全てを足した重みは、$\lambda'$ で
$$
 \mathcal G_{\lambda'}(r)\, K_{H+\langle z/r\rangle,\lambda'}(bz/p)
 \le\mathcal G_{\lambda'}(r).
$$
従って $v>1$ では $2\pi^2\lambda' v\le c_2(l+1)/2$ となるよう $c_1$ を小さくし、$v\le1,\ |B_p(1)|<p$ では (520) を使う。(596) から、これらの部分は (623) の第一項以下となる。

$v\le1,\ |B_p(1)|=p$ を扱う。(597) の $kR'$ を $\sqrt k R_0$ に替える。窓の $B_p(1)$ の条件に使う $H_I$ の元は全桁に持ち上げられる。従ってその窓でありうる分子の数は $W|A_{I'}(pr,T)|$ 以下で
$$
 T=4(1+\sqrt k R_0)^2=O(1+U^5).
$$
一分子の $K_{\lambda'}$ は 1 以下である。(597) の右辺の $N^{C_6}$ の代わりに $\exp(O(1+U^5))$ が付く。(523) の右辺に $Z^{D_1}$ を掛ければ (622) で同じ証明が使える。$v=1$ の測度上界もここに含めた。$m\ge U^{16}\ge(\log N)^{16}$ なので $N^{O(1)} Z^{D_1}e^{O(1+U^5)-c_3m}\le e^{-c_4m}$。層の和で $\sum_l e^{-c_2l}$ を掛けても (623) の最後の項で処理できる。$\square$

## 80.2　分母をランダムに含める

$y=e^{\alpha N}$ とし、$m_i=2^{-i}\log y,\ i=1,2,\ldots$ を $m_i\ge Z$ まで採る。$e^{m_i}<p\le e^{2m_i}$ の素数を大きい段と呼ぶ。$R_L$ はこの各段で確率 $2A_L/p$ の独立抽出をし、段内の個数 $\le B_i$ に条件づけた積。$A_L\ge1$ は定数、$B_i=\max(2s(i+1)+1,B_*)$、$s,B_*$ は固定正整数。段は独立とする。$B_*$ は (525) を使える大きさに採る。

$\mu_0$ は (622) の第二条件を満たし
$$
 \log q\le C'Z\log Z,\qquad
 \text{$q$ の素因数は大きい段に属さない}\quad(q\in\operatorname{supp}\mu_0)
$$
とする。積の記号 $qR_L$ では $\mu_0$ と抽出は独立に掛ける。

**補題80b.** 固定定数に応じた十分小さい $\alpha_0>0$ に対し $0<\alpha\le\alpha_0$ なら
$$
 \begin{split}
 \int\mathbb E \mathcal G_{\lambda_0}(qR_L)\,d\mu_0(q)
 &\ll \int\mathcal G_{\lambda_0/2}(q)\,d\mu_0(q)+O(N^{-10}),\\
 \int\mathbb E \mathcal G_{\lambda_0}^\circ(qR_L)\,d\mu_0(q)
 &\ll\int\mathcal G_{\lambda_0/2}^\circ(q)\,d\mu_0(q)
          +(\sqrt\alpha+N^{-c})\|\mu_0\|+O(N^{-10}).
 \end{split}
 \tag{624}
$$
$\|\mu_0\|$ は総質量。

**証明。** 第66章の段を一つずつ、個数上限を 0 から一つずつ上げる方法を使う。$r$ はその時点の積。抽出条件が変わっても (525) 上側により、$D_0$ を大きくして (622) が使える。分母の大きさには
$$
 L_i=C_6(i+1)+C' Z(\log Z)/m_i
$$
を使う。$\Delta_i=c_5/(B_i(i+1)^2)$ とし $\sum B_i\Delta_i\le\lambda_0/2$ とする。$m_i\ge Z$ なので段数は $O(\log N)$。$\alpha_0$ を小さくすれば、全ての段で $L_i m_i\le c_1 N\Delta_i$。余分な $C' Z\log Z$ は $o(N/(\log N)^3)$ である。

(528) の第一項で強さを下げる際、(614) により $1+O(N^{-3/100})$ を掛ける。定数項を省いても同じ計算でよい。$\mathcal G^\circ$ の積分を $V$ とし、(623) を使うと一回ごとに
$$
 V_{\rm new}\le(1+C_7N^{-3/100})V_{\rm old}
 + C_7 L_i\sqrt{\frac{L_i m_i}{N\Delta_i}}\,(V_{\rm old}+\|\mu_0\|)
 +O(e^{-cm_i}).
$$
第二の係数の全回の和は
$$
 \ll \sqrt\alpha \sum_i (i+1)^4 2^{-i/2}
       +O((\log N)^{C_8}\sqrt{Z/N})
 \ll\sqrt\alpha+N^{-c}.
$$
$L_i^{3/2}$ を二項それぞれの $3/2$ 乗の和で抑え、二項目には $m_i\ge Z$ を使った。回数は $O((\log N)^2)$。最終強さを $\lambda_0$ に上げる際にも (614) を使える。反復して第二式を得て、定数項を戻すと第一式が出る。大きい段が空の場合は (614) だけでよい。$\square$
