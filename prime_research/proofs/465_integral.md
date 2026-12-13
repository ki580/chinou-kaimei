# 465　長い因子の寄与を定数まで求める

第457、458章の記号を局所的に使う。$H<k\le2H,\ h=2k$。$Z=H^{1/25}$ とする。別の選択
$$
 Z=\exp\!\left((\log(4H))^{2/3}\sqrt{\log\log(4H)}\right)
 \tag{2090}
$$
も十分大きい $H$ で扱う。以下「微小」は第一の選択である絶対 $c>0$ による $O(H^{-c})$、第二の選択で任意の固定 $A$ による $O_A((\log(4H))^{-A})$ を意味する。有限回の和や対数冪を掛ける操作でこの性質は保たれる。$H^{.94}\le M\le 2H$ とし、$M$ の素因数は $h$ を割る。

## 465.1　軸と無限和との差

(2065) の上限を $W=M$ とする。$V(e)=\sum_{(i,e)=1}v(i)$、従って $V(1)=V_0$。各固定 $\epsilon>0$ で
$$
 \sum_i |v(i)|i^{1/4}\ll_\epsilon H^\epsilon.
 \tag{2091}
$$
$p\mid h$ の局所因子が $1+O(p^{-3/4})$ で十分大きい $p$ では $p^\epsilon$ 以下、その他は絶対収束するためである。これにより軸の分は調和数の定数まで求まり
$$
 \sum_{e\le M}\lambda(e)=V_0(\log M+\gamma)-\sum_i v(i)\log i+\text{微小}.
 \tag{2092}
$$
実際 $i\le M$ の誤差 $O(i/M)$ と $i>M$ での $1+\log(i/M)$ をともに $O((i/M)^{1/4})$ で抑える。

(2065) 第一項の $MP$ からはみ出す二つの裾の合計は
$$
 MP-M\sum_{\substack{d,e\le M\\(d,e)=1}}\frac{\lambda(d)\lambda(e)}{de}
 =2\sum_{e\ge1}\frac{\lambda(e)V(e)}e\,\frac{\varphi(e)}e+\text{微小}.
 \tag{2093}
$$
二重に引く部分は (2064) より $O(1/M)$。一つの裾で $d=ij$ と開くと
$$
 \frac M i\sum_{\substack{j>M/i\\(j,e)=1}}\frac1{j^2}
 =\frac{\varphi(e)}e+O(\tau(e)\min(1,i/M)).
$$
単元の個数の誤差 $O(\tau(e))$ から部分和分、$M/i<1$ では自明評価を使った。$(i,e)=1$ の $v(i)$ を掛け (2091) と $\sum_e\lambda(e)\tau(e)/e\ll1$ で結論を得る。

## 465.2　長い $d$ を積分で置き換える

(2066) の $Z<d\le M$ の部分を $U_{>Z}$ とする。すると
$$
 U_{>Z}
 =\sum_{e\ge1}\frac{\lambda(e)V(e)}e
       \sum_{b\mid e}\mu(b) I(1/b)+\text{微小},\qquad
 I(u)=\int_u^\infty\psi(t)\frac{dt}{t}.
 \tag{2094}
$$

証明する。第458章の三領域を使い、区画の端を $Z,M$ で切る。どの評価も部分区間で有効である。$D\ge Z/2$。第一の選択では $i\le B=H^{1/1000}$ で畳み込みを切り、(2091) で裾は微小。第二の選択では第458章と同じ $B=\exp(l^3)$ と (2064) を使う。

- $E\ge D^{3/4}$ での (2067) の誤差 $O(l^{O(1)}BD^{.55}/E)$ は微小。
- $E<D^{3/4},\ DE\le M^{.9}$ では (2069) の指数に現れる $(\log T)^3/(\log F)^2$ は、第一では $\gg\log H$、第二では $\gg l^{3/2}$。$T=D/(ie)$。高さ $\lceil H\rceil$ で (2070) に入れるとどちらも微小。
- 残りでは $D>M^{18/35}$ なので積分との誤差 $O(l^{O(1)}B(e/D+M/D^2))$ も微小。$i>B$ の積分係数を戻す費用も微小である。

最後の範囲で得た (2071) の積分を、全ての $e$、全実区間 $(0,M]$ に延ばす。$e>M^{.02}$ の部分の積分は (2071) の後の評価と $\lambda(e)\ll_\epsilon e^{-1+\epsilon}$ により元の部分も延長後も微小。小さな $e$ で除外されていた $D$ は $D\ll M^{.9}$ に限られ、各 $b\mid e$ について原始関数の有界性からその積分の合計は $O(bM^{-.1})$。従って除外部分も微小。$t=M/(bx)$ と置換すると (2094) を得る。

## 465.3　鋸歯の積分

正整数 $b$ で
$$
 I(1/b)=\tfrac12\log(2\pi)-1/b-\tfrac12\log b.
 \tag{2095}
$$
実際 $\int_1^n\psi(t)dt/t=n-1-(n-\tfrac12)\log n+\log((n-1)!)$ を Stirling の公式に入れ、$(1/b,1)$ では $\psi(t)=t-1/2$ を積分する。$\sum_{b\mid e}\mu(b)/b=\varphi(e)/e$ なので $1/b$ 項が (2093) と消し合う。$\sum_{b\mid e}\mu(b)\log b=-\Lambda(e)$、$\Lambda$ は von Mangoldt 関数。$\lambda$ の台で $e>1$ なら素数だけに残る。以上から
$$
 \begin{split}
 C_t(M)&=MP-V_0(\log M+G)+B_\lambda-2U_{\le Z}+\text{微小},\\
 B_\lambda&=\sum_i v(i)\log i-\sum_p\frac{\lambda(p)V(p)}p\log p\\
 &=V_0\sum_p\frac{(p-3)\lambda(p)-1}{(p-1)(1+\lambda(p))}\log p .
 \end{split}
 \tag{2096}
$$
最後の行は対数微分と $V(p)=V_0/((1-1/p)(1+\lambda(p)))$ による。ここで $U_{\le Z}$ は (2066) の $1<d\le Z,\ 1\le e\le M$ の分。
