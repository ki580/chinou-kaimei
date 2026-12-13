# 86　ブロックでの大きな素因数の費用

## 86.1　一つ増やすとき

$\mathcal G_A,\mathcal G_A^\circ$ は (651) のもの、$F$ は第83章の一族。$A\subset F$、$|F\setminus A|\le \tau n/200$。$\mu$ は (622) を $Z=B$ で満たす有限測度。$m\ge B$、$1\le L\le C_2\log N$ とし、$A'$ は $A$ から $\lceil\Delta |A|\rceil$ 個を無作為に除いたものとする。$0<\Delta\le1/4$。

**補題86.** ある $c_1,c>0$ に対して $Lm\le c_1N\Delta$ なら
$$
 \int\sum_{\substack{e^m<p\le e^{2m}\\p\nmid r}}
 \frac{\mathcal G_A(pr)-\mathcal G_A(r)}p\,d\mu(r)
 \ll L\sqrt{\frac{Lm}{N\Delta}}\,
         \mathbb E_{A'}\int\mathcal G_{A'}(r)\,d\mu(r)
      +e^{-cm}.
 \tag{659}
$$

**証明。** 第65章と同じく窓を使うが、窓の端をブロックの端に揃える。$M=\lceil C_3 Lm/B\rceil B$ とし、長さ $M$ から $2M$ で、$A$ のブロックが少なくとも一定比率を占める互いに素な窓を $k\gg N/M$ 個採る。$A$ は正の密度を持つので $C_3$ を大きく固定した後 $c_1$ を十分小さくすればよい。窓内の $A$ のブロックを $I$ とする。第0段で (648) を $m'=2m$ に使うと
$$
 \sum_{e^m<p\le e^{2m}}\frac1p\sum_{b\bmod p} K'_r(b/p)\ll L .
 \tag{660}
$$
$\log r\le Lm$、$B|I|\gg M$ であるため。$C_3$ は後でさらに大きくできる。

$p\nmid r$、$\theta=b/p+w/r,\ b\ne0\bmod p$ で (659) 左辺の差を書き、$l\le\Delta E_A(\theta)<l+1$、$l\ge0$ 整数で分ける。$K_A=0$ は除く。各層で
$$
 K_A(\theta)\le e^{-l}\mathbb E_{A'} K_{A'}(\theta),
 \qquad E_I(\theta)\le v:=2(l+1)/(k\Delta)
 \quad\text{が少なくとも半分の窓で成立}.
$$
第一式は (652)、第二式は窓の和を使う。条件を満たす窓での和の平均の 2 倍を使う。一窓で
$$
 B_p(v)=\{b\bmod p:\exists w\bmod r,\ E_I(b/p+w/r)\le v\}.
$$
(646),(660) より $\sum_p |B_p(v)|/p\ll L e^v$ である。各 $b$ で $w$ を全て足した $K_{A'}$ は (651) より $\mathcal G_{A'}(r)$ 以下である。

$v>1/8$ なら、$c_1$ を小さくして $k\Delta\ge8$ とすれば $e^{-l+v}\ll e^{-l/2}\sqrt v$ である。$v\le1/8$ では $|B_p(1)|<p$ の場合を先に考える。$h'=\lfloor(2v)^{-1/2}\rfloor$ とする。$B_p(v)$ の $h'$ 項和を作ると、(644) と $\sum_{i\in I}d_{0,i}^2\le E_I$ により和の $\sum_{i\in I}d_{0,i}^2$ は $1/2$ 以下。$-\log(1-u)\le2u$ を $0\le u\le1/2$ で使うと、その和は $B_p(1)$ に入る。従って (520) と同じく
$$
 |B_p(v)|-1\ll\sqrt v\,(|B_p(1)|-1).
$$
$b=0$ は要らず、$v=1$ での総和を使える。これらの場合は $l$ で足して (659) の第一項が得られる。

### 射影が全体を覆う例外

$v\le1/8,\ |B_p(1)|=p$ の場合を考える。窓長を $M'$、窓を下に移した $J_i$ 全体の桁集合を $J'$ とする。$|J'|\gg M'$ である。$q=pr$ とし、窓の移動によって分子を奇数法で置換する。$E_I(a/q)\le1$ の分子の総数を $W(q)$ と書く。$|B_p(1)|=p$ なら $W(q)\ge p$。次を示す。
$$
 W(q)\le C e^{C\rho}|A_{J'}(q,C\rho)|,\qquad
 \rho=1+M'/(\log N)^4 .
 \tag{661}
$$

全自由桁が公平独立な確率を基準とする。窓内の実分布の密度 $f$ は $\|f\|_2^2\le\|f\|_\infty\le e^\rho$。分子 $a$ の指数関数を $u_a=e(aX_I/q)$、$X_I$ は窓内の整数とする。対象の分子では $|\langle f,u_a\rangle|\ge e^{-1/2}$。一方、基準での内積は
$$
 |\langle u_a,u_b\rangle|
 \le e^{-2D_{J'}((a-b)/q)}
$$
である。$|\cos\pi x|\le e^{-2\|x\|^2}$ による。互いに $D_{J'}((a-b)/q)>4\rho$ となる極大集合を採る。その大きさを $w$ とすれば Gram 行列の最大固有値は $1+we^{-8\rho}$ 以下である。従って $w/e\le e^\rho(1+we^{-8\rho})$ で、$w\ll e^\rho$。各中心からの差は (483) の集合で覆える。これで (661) を得た。

$L\ll\log N$ から $\rho=o(m)$ である。$C_3$ を十分大きくすれば (484) が使え、第65章の (522) と同様に
$$
 1_{\{|B_p(1)|=p\}} W(pr)
 \le e^{-c_4m} W(pr)^{1+c_4}
 \ll\frac{\exp(-c_4m+O(\rho))}{M'}
 \sum_{\substack{1\le u<M'\\|J'_u|\ge c_4M'}}G_{J'_u,1}(pr).
 \tag{662}
$$
$G$ は (511) の元の量、$J'_u=J'\cap(J'-u)$ である。$c_4>0$ は桁密度による。(523) で (622) の $Z^{D_1}$ を掛ければ右の各 $G$ の $1/p$ の和と $\mu$ 積分は $N^{O(1)}$ 以下。ここでも第65章と同じ順序で $c_4$ の後に $C_3$ を十分大きく選ぶ。$m\ge B$ なのでこの多項式は吸収できる。各分子の重みは $e^{-l}$ 以下で、窓平均と $l$ の和を取っても $O(e^{-cm})$ である。これで (659) が示された。$\square$

## 86.2　反復

$\mu_0$ と $R_L$ は第80章と同じで $Z=B$ とする。すなわち初めの法は $\log q\le C_0B\log B$、大きい段と素因数を共有せず、(622) の約数条件を満たす。$\mathcal A_F=\{A\subset F:|F\setminus A|\le\tau n/200\}$ と書く。十分小さい固定 $\alpha_0>0$ と $0<\alpha\le\alpha_0$ について
$$
 \begin{split}
 \int\mathbb E\mathcal G_F(qR_L)\,d\mu_0(q)
 &\ll \sup_{A\in\mathcal A_F}\int\mathcal G_A(q)\,d\mu_0(q)+O(N^{-10}),\\
 \int\mathbb E\mathcal G_F^\circ(qR_L)\,d\mu_0(q)
 &\ll \sup_{A\in\mathcal A_F}\int\mathcal G_A^\circ(q)\,d\mu_0(q)
      +(\sqrt\alpha+N^{-c})\|\mu_0\|+O(N^{-10}).
 \end{split}
 \tag{663}
$$

**証明。** (528) を最終段階から一回ずつ戻す。段 $i$ の上限一つ分で (659) の $\Delta_i=c_5/(B_i(i+1)^2)$ を使う。$\sum_i B_i\Delta_i<\tau/400$ とし、丸めで失うブロック数は $O(\log^2 N)=o(n)$ なので全て $\mathcal A_F$ 内である。(528) の第一項は $K_A\le K_{A'}$ より同じ $A'$ で抑えてよい。$A'$ はこの時点の分母や $p$ から独立であり、積分の後で上限を採れる。

$L_i=C_6(i+1)+C_0B(\log B)/m_i$ は $O(\log N)$。第80章と同じく $L_im_i\le c_1N\Delta_i$ とでき、$\sum_i B_i L_i\sqrt{L_i m_i/(N\Delta_i)}\ll\sqrt\alpha+N^{-c}$。$B/N=O(N^{-\sigma})$ を使う。各回で $\mathcal G^\circ$ の積分は、直前の積分にこの増加率の項と $e^{-cm_i}$ を加えて抑えられる。増加率の項では $\mathcal G=\mathcal G^\circ+1$ により総質量も加える。積を指数関数で抑えれば (663) となる。$\square$
