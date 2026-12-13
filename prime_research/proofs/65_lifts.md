# 65　一つの素数の上にある全ての分数を調べる

## 65.1　増加分の見積もり

$|J|\ge\delta N,\ J\subset[0,N)$。$a_1,a_2,\delta$ と $D_0\ge1$ は固定。$I=\{p:e^m<p\le e^{2m}\},\ m\ge3\log N$。奇数、平方自由な確率変数 $r$ は
$$
 \log r\le Lm,\qquad
 \Pr(v\mid r)\le D_0^{\omega(v)}/v\quad(v\text{ 平方自由、奇数}),\qquad L\ge1
 \tag{517}
$$
を満たす。独立性は不要。$a_1\le\lambda'<\lambda\le a_2$、$\Delta=\lambda-\lambda'$ とする。

**補題65.** ある $c,c_1>0$ について $Lm\le c_1 N$ なら
$$
 \mathbb E_r\sum_{\substack{p\in I\\p\nmid r}}\frac1p
 \{G_{J,\lambda}(rp)-G_{J,\lambda}(r)\}
 \ll L\sqrt{\frac{L m}{N\Delta}}\ \mathbb E_r G_{J,\lambda'}(r)+N^{-c}.
 \tag{518}
$$
定数は $\delta,a_1,a_2,D_0$ のみに依存する。特に $\Delta$ を小さくする費用は明示した通りである。

## 65.2　長い窓から短い窓へ

$M=\lceil C Lm\rceil$ とし、$C$ は以下の条件を満たす十分大きい固定数とする。$c_1$ を小さく取り、長さ $M$ から $2M$ の連続窓に分ける。自由桁の密度が $\delta/2$ 以上の窓を $t\gg_\delta N/M$ 個採れる。各 $r,p$ について分子を
$$
 z=b/p+w/r\pmod1,\qquad b\ne0\bmod p
$$
と書く。これらは (518) 左辺の差の全項である。$l\le\Delta D_J(z)<l+1$ に分けると
$$
 g_{J,\lambda}(z)\le e^{-8l}g_{J,\lambda'}(z)
$$
である。少なくとも半数の窓 $U$ で
$$
 D_{J\cap U}(z)\le v_l:=\frac{2(l+1)}{t\Delta}
 \tag{519}
$$
が成り立つ。第62章と同様に窓の平均の 2 倍を使う。

$v_l>1$ の層では条件を捨て、(515),(516) により $e^{-8l}O(L)G_{J,\lambda'}(r)$ で抑える。これは $e^{-8l}O(L\sqrt{v_l})G_{J,\lambda'}(r)$ 以下。以後は $v_l\le1$ とし、窓を一つ固定する。窓を下に移した桁集合を $J'$ とする。移動の際、$b,w$ はそれぞれ全単射で置換される。

## 65.3　法 $p$ へ射影した和

$$
 B_p(v)=\{b\bmod p:\text{ある }w\bmod r\text{ について }D_{J'}(b/p+w/r)\le v\}.
$$
$0\in B_p(v)$ で、$h^2v\le1$ のとき $h B_p(v)\subset B_p(1)$ が三角不等式から従う。$hB$ は $h$ 項の和集合。$|B_p(1)|<p$ なら Cauchy–Davenport の不等式 $|X+Y|\ge\min(p,|X|+|Y|-1)$ から
$$
 |B_p(v_l)|-1\le 2\sqrt{v_l}\,(|B_p(1)|-1).
 \tag{520}
$$
$h=\lfloor v_l^{-1/2}\rfloor$ を使った。ここでは分子が何通りの $w$ から来たかを問わない。

(513) によって $b\in B_p(1)$ なら $K_{J',\lambda',r}(b/p)\ge e^{-2\pi^2 a_2}$ である。実際、$w/r$ だけ動かしても $K$ は変わらない。従って (515),(516) で
$$
 \sum_{p\in I,\ p\nmid r}\frac{|B_p(1)|}{p}\ll L.
 \tag{521}
$$
一方、(519) を満たす $b$ を固定して、元の全桁での重み $g_{J,\lambda'}(b/p+w/r)$ を $w$ で全て足しても (513) により $G_{J,\lambda'}(r)$ 以下。この二つと (520) によって、$|B_p(1)|<p$ から来る寄与は
$$
 e^{-8l}O(L\sqrt{v_l})G_{J,\lambda'}(r)
$$
以下となる。上の二回で同じ (513) の下側と上側を別々に使った。

## 65.4　射影が法 $p$ 全体を覆うとき

$|B_p(1)|=p$ なら $|A_{J'}(pr,1)|\ge p$ である。この場合には (519) による低い二乗和の分子を直接数える。$M'=|U|$ とし、(484) で得る定数を $c_2=c_2(\delta/2)>0$ とする。$C$ が十分大きいので $\log_2(pr)\le M'$。従って
$$
 1_{\{|B_p(1)|=p\}} |A_{J'}(pr,1)|
 \le e^{-c_2 m}|A_{J'}(pr,1)|^{1+c_2}
 \ll \frac{e^{-c_2m}}{M'}\!
 \sum_{\substack{1\le s<M'\\ |J'_s|\ge c_2 M'}} G_{J'_s,1}(pr).
 \tag{522}
$$
(512) によって半径一定の個数を $G$ の定数倍で抑えた。

固定したこの $J'_s$ について
$$
 \mathbb E_r\sum_{p\in I,\ p\nmid r}\frac1p G_{J'_s,1}(pr)
 \ll 1+ S(J'_s,e^{(L+2)m};2D_0,8)
 \ll_{\epsilon} (M')^\epsilon .
 \tag{523}
$$
実際、分母を既約化して $q\mid pr$ とする。$p\nmid q$ では (517) と $\sum_{p\in I}1/p=O(1)$ を使う。$p\mid q$ では (517) を $q/p$ に使い、$p$ の選択は高々 $\omega(q)$ 個。$q=1$ は定数。これで最初の不等式が従う。最後は第62章を密度 $c_2$、指数 $\epsilon=c_2$ で使う。ここでの $\eta$ に合わせて $C$ を選べば $(L+2)m\le\eta M'$。選ぶ順序は $c_2,\epsilon,\eta,C,c_1$ でよい。

$m\ge3\log N,\ M'\le N$ なので (522),(523) の結果は $O(N^{-2c_2})$。この部分は $e^{-8l}$ を掛けて層で足しても同じ桁である。残りの部分には $\sum_{l\ge0}e^{-8l}\sqrt{l+1}<\infty$ を使えば、窓の平均を含めて (518) となる。$\square$

ここでは $r$ の確率分布が (517) に従うことを最後の (523) で初めて使った。ある特殊な $r$ に集中した組合せの例外を処理するためである。
