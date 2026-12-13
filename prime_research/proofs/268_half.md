# 268　線形に一歩を予測するときの半分則

**定理268.** 第265章と同じく $a(n)$ は $\theta(n),\Lambda(n),L1_{\mathbb P}(n)$ のいずれか、$c_0=1,\ \sum_{s=0}^H|c_s|\le X^C$、$b$ は自由とする。$\delta=\log H/\log X$ と置く。任意の固定 $\eta>0$ に対し $1\le H\le X^{4/5-\eta}$ なら
$$
 \boxed{\quad
 \frac1X\sum_{X<n\le2X}
     \left|\sum_{s=0}^H c_s a(n-s)-b\right|^2
 \ \ge\ \left(\frac{1-\delta}{2}-o_{C,\eta}(1)\right)L .
 \quad}\tag{1447}
$$
例えば過去の長さ $\sqrt X$ で誤差の比率は少なくとも $1/4$ となる。$H=X^{o(1)}$ では第246章の下界が大きい。未来を含めた任意の係数に対する評価は第249章を参照されたい。

## 268.1　厚みを付けたスペクトル

$0<\epsilon<\min(\eta/10,1/100)$ を固定し
$$
 \sqrt H X^{3\epsilon}\le R<r\le2R\le X^{1/2-\epsilon}
$$
の二進区間を取る。$\ell=X^{-2\epsilon}/H$、$w_\ell$ は第265.1節のもの。$g$ も第265.3節のものとし、$f=g,g',\ldots,g^{(D)}$ を扱う。$\beta=a_0/r$ は既約、$r$ は平方因子なしとして
$$
 S_f(\beta)=X^{-1}\sum_y a(y)f(y/X)e(y\beta),\qquad
 \mathcal S_f(\alpha)=\sum_{\beta} w_\ell(\alpha-\beta)|S_f(\beta)|^2 .
$$
和は各二進区間内で取る。加法的大篩で $\int\mathcal S_f\ll_{f} L$ なので測度 $o(L^{-3})$ を除き $\mathcal S_f\ll L^6$。また同じく測度 $o(L^{-3})$ を除き
$$
 \mathcal S_g(\alpha)\ge(\log 2-o(1))\left(\int g\right)^2 .
 \tag{1448}
$$

実際、$\theta$ なら $S_g$ は主項 $\mu(r)\varphi(r)^{-1}X^{-1}\sum_y\theta(y)g(y/X)$ と $E_r/X$ に分かれる。主項の二乗は第265.1節と素数定理で所望の大きさ。誤差の二乗は非負。交差項の畳み込みの二乗積分は、定数倍を除けば (1441) の $b_r=\mu(r)$ として
$$
 \le \sum_{k\in\mathbb Z}|\widehat w(\ell k)|^2|A(k)|^2\ll X^{-c}
$$
となる。$|k|\le H X^{3\epsilon}$ で補題267の $H$ に $H X^{3\epsilon}$ を代入し、外側は変換の減衰と自明な多項式上界を使う。素数指示では $g(u)L/\log(Xu)$ が同じ計算を許す。$\Lambda$ では $\theta$ との差が一分数ごとに $O(X^{-1/2}L^2)$ である。したがって差の二乗で作った非負の $\mathcal S$ の積分は $O(R^2 L^4/X)$。Markov の不等式と二乗和ノルムの三角不等式で (1448) が従う。

## 268.2　予測誤差への変換

(1448) と導関数の上界が全二進区間で成り立ち、第265.2節 (1433) を満たし $|p(\alpha)|\ge X^{-1}$ である点を $G$ とする。除外測度の議論は同じで (1435) を得る。

第265.3節の $Y,S$ を使う。$S(\beta)$ を Taylor 展開すると
$$
 S(\beta)=p(\beta)S_g(\beta)
 +\sum_{j=1}^D\frac{\sum_s c_s s^j e(s\beta)}{j! X^j}S_{g^{(j)}}(\beta)
 +O(X^{-10}).
$$
$\alpha\in G$ として $\sum_\beta w_\ell(\alpha-\beta)|\cdot|^2$ の平方根をノルムに取る。第一項は (1434),(1448) により $(\sqrt{\log 2}\int g-o(1))|p(\alpha)|$ 以上。残る和は
$$
 \ll_{g,D}|p(\alpha)| L^3\sum_{j=1}^D(H X^\epsilon/X)^j=o(|p(\alpha)|).
$$
$O(X^{-10})$ の項も点の個数と $w_\ell$ の一様上界から十分に小さい。従って $G$ 上で積分して二進区間ごとに
$$
 \sum_\beta |S(\beta)|^2\ge(\log2-o(1))\left(\int g\right)^2.
$$
異なる区間を含む全分数で大篩を使い、第265章と同じ極限を取れば (1447) が従う。$\square$

**意味.** 法 $R$ の成分のうち、$R^2$ が履歴長より十分大きい帯は、予測器が一つの周波数を操作できる幅の中に多数の成分を持つ。この帯の寄与を各桁で合計すると $\log(\sqrt X/\sqrt H)$ になる。この帯の外で情報が消えると主張しているわけではない。とくに $H\ll X^{o(1)}$ での追加項は別の構造から出ている。
