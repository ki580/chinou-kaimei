# 40　配置が一度も現れなくなる境界

## 40.1　どの配置を抽出したかが効く

第38章の A と P の両方で $k\sim cL/\ell$、$0<c<\infty$ とする。$p$ 個の箱に $k$ 回独立に球を置くときの空箱数を $M_p^0$ とし、二つの分布を
$$
 M_p^{\mathrm A}\ \overset d=\ (M_p^0\mid M_p^0>0),\qquad
 M_p^{\mathrm P}\ \overset d=\ 1+\text{$p-1$ 個の箱での空箱数}
$$
とする。$p$ の間では独立に考える。$j=\mathrm A,\mathrm P$、$\lambda_p=p(1-1/p)^k$ とおき
$$
 \begin{split}
 m_j&= k\ell-\sum_{p\le z}\mathbb E\log(M_p^j/\lambda_p),\\
 s_j^2&=\sum_{p\le z}\operatorname{Var}\log M_p^j,\qquad z=L^{100}.
 \end{split}
 \tag{334}
$$
小素数と有限な箱の計算で決まる量である。

**定理案 40a。** 各実験で
$$
             \frac{\log H-m_j}{s_j}\ \Longrightarrow\ \mathcal N(0,1).
 \tag{335}
$$
この主張は第37章の解析的入力を必要としない。$v\log v=k,\ v>1,\ B_v=v/(\log v)^2$ とする。$N$ を平均 $e^u$ の Poisson 変数として $Y_{\mathrm A}(u)\overset d=(N\mid N>0)$、$Y_{\mathrm P}(u)=1+N$ と書くと
$$
 \begin{split}
  m_j&=k\log(LV(v))+\vartheta(v)-(c_j+o(1))B_v,\qquad
  s_j^2\sim d_j B_v,\\
  c_j&=\int_{\mathbb R}\big(\mathbb E\log Y_j(u)-u_+\big)\,du,\qquad
  d_j=\int_{\mathbb R}\operatorname{Var}\log Y_j(u)\,du>0,\\
  &\hspace{10mm} c_{\mathrm P}>c_{\mathrm A}.
 \end{split}
 \tag{336}
$$
$V(v)=\prod_{p\le v}(1-1/p)$、$\vartheta(v)=\sum_{p\le v}\log p$。従って $\log H$ の中心の差は標準偏差をはるかに超え、一度見つかった配置は、単に許容である配置より再び見つかりやすい。差は小さい素数での余りの個数によって説明できる。

**定理案 40b。** 第37章の解析的入力を仮定する。$I\subset(0,X]$ は任意の決めておいた区間で、長さを $D\ge X^\theta$、$2/15<\theta\le1$ 固定とする。$N_I=\sum_{t\in I} Z_{\mathbf h}(t)$、$\Lambda_I=D/H$、$\mathcal T=L^{1/10}$ と書く。任意の固定 $\varepsilon>0$ に対し
$$
 \begin{split}
 &\Pr(\log\Lambda_I\le-\mathcal T,\ N_I\ge1)=o(1),\\
 &\Pr(\log\Lambda_I\ge \mathcal T,\ |N_I/\Lambda_I-1|>\varepsilon)=o(1),\\
 &\Pr(N_I\ge1)=\Phi\left(\frac{\log D-m_j}{s_j}\right)+o(1).
 \end{split}
 \tag{337}
$$
全ての $I$ について同時に起こることを主張する式ではない。$\Phi$ は標準正規分布関数。特に $k$ による境界の位置と幅は、$\log D\sim\gamma L$、$2/15<\gamma\le1$ のとき、(334) の $m_j$ が初めて $\log D$ 以上になる整数を $k_j$ と書いて
$$
 \begin{split}
 k_j&\sim\gamma L/\ell,\qquad
      s_j(k_j)/\ell\sim \sqrt{d_j\gamma L}/\ell^3,\\
 k_{\mathrm P}-k_{\mathrm A}
       &\sim(c_{\mathrm P}-c_{\mathrm A})\,\gamma L/\ell^5,\\
 k&=k_j+\lfloor a\,s_j(k_j)/\ell\rfloor
    \quad\Longrightarrow\quad \Pr(N_I\ge1)\longrightarrow\Phi(-a)
 \end{split}
 \tag{338}
$$
となる。$a$ は固定実数。境界を数値的に求めるには有限和 (334) を使う。(336) の漸近式だけで境界の幅までの精度を主張できない。

## 40.2　空箱と二つの実験

P に関する分布の計算は第36章と同じである。A の計算を与える。$a_p=\Pr(M_p^0>0)$ は二次モーメント法により
$$
       \lambda_p/(1+\lambda_p)\le a_p\le\min(1,\lambda_p),
 \qquad \mathbb E(M_p^0)_2\le\lambda_p^2 .
$$
$(y)_2=y(y-1)$。後者は二つの箱が空である事象の負の相関である。$u=\log p-k/p$ とする。

- $u\le0$ では $\lambda_p\le e^u\le1$。$\log M_p^{\mathrm A}$ の一次、二次モーメントはともに $O(\lambda_p^2/a_p)=O(e^u)$。整数 $m\ge1$ で $\log m$ と $\log^2 m$ は $m(m-1)$ 以下である。
- $u>0$ で $\lambda_p=e^u(1+o(1))$ 一様である。$\lambda_p\ge2$ の場合、$\operatorname{Var} M_p^0\le\lambda_p$ と Cauchy–Schwarz から
$$
 \mathbb E\left|\log(M_p^{\mathrm A}/\lambda_p)\right|
        \ll (1+u)e^{-u/2},\qquad
 \operatorname{Var}\log M_p^{\mathrm A}\ll (1+u^2)e^{-u}.
$$
実際、空箱が $\lambda_p/2$ 以上なら平均値定理を使い、それより少ないとの条件つき確率は $O(1/\lambda_p)$ であり対数の差は $\log\lambda_p$ 以下。$\lambda_p<2$ の範囲は有界な二次モーメントでよい。
- $p>2k$ では条件づけ不要で $M_p^0\ge p-k$。分散 $\le k$ だから、対数を平均の周りで二次まで評価して $\big|\mathbb E\log(M_p^0/\lambda_p)\big|+\operatorname{Var}\log M_p^0\ll k/p^2$。

$u$ が有界で収束するとき、固定次数 $b$ の下降階乗モーメント $(p)_b(1-b/p)^k$ は $e^{bu}$ に近づき、空箱数は Poisson 極限を持つ。正である条件の確率は正の極限を持ち、高次モーメントの有界性から対数のモーメントにも極限が通る。$u\le0$ に対して $-\log\lambda_p$ の寄与を別に足すと (336) の主要項が出る。残りは $du/dp=(1+k/p)/p$ と素数定理から第36章と同様に積分になる。詳細には、有界な $u$ の各区間に入る素数個数は区間長の $(1+o(1))B_v$ 倍、$p\in[v/2,2v]$ の単位幅の $u$ 区間には $O(B_v)$ 個である。これには誤差 $O(v/\log^4 v)$ の素数定理で十分。$p<v/2$ では $e^u\ll1/v$、$2v<p\le2k$ では $u\ge(\log v)/2$ なので、上記の包絡評価を素数個数に掛けると $o(B_v)$。$p>2k$ の誤差も $O(1)$ である。最後に $Y_{\mathrm P}$ は $Y_{\mathrm A}$ をその大きさに比例して重くした分布で、$\log$ は厳密に増加する。従って各有限な $u$ で平均対数が厳密に大きい。これで (336) が分かる。

(335) は独立実験では各項の変動幅が $O(\ell)=o(s_j)$ であるから、中心極限定理と各固定モーメントの収束が成り立つ。例えば三次以上の各累積量は次数を $a$ として $O_a(\ell^{a-2}s_j^2)$ である。A の実際の配置では $p\le k$ の全ての法に $k<p\le z$ の任意の固定個数の法を追加しても、積は $X^{o(1)}$。各行の相対誤差 $X^{-1+o(1)}$ で一様となり、条件づけ後も同じ精度である。P では固定個数の $p\le z$ の積は $L^{O(1)}$ なので Siegel–Walfisz から任意の対数べき精度で各行の非零剰余の分布が分かる。従って各固定次数のモーメントを展開し全て足しても $o(1)$ の誤差とできる。$p\le w$ で全て $M_p=1$ となる確率が $1-o(1)$ なので (321) を使って分布の主張 (335) が従う。


## 40.3　出現個数の集中

$\mathrm A_u$ と P で、格子に限った個数を $N$ とする。$(N)_r$ は下降階乗。$r=1,2$ とすると $I$ 上の格子点の個数が $D/W+O(1)$ であるため、(322) より
$$
 \mathbb E\left[\frac{(N)_r}{\Lambda_I^r}\, f(\log H)\right]
    =(1+O(k/L))\,\mathbb E_\circ f(\log H)+O(L^{-5}).
 \tag{339}
$$
$r=0$ でも第39章 §2 から従う。$f=1,\ r=1$ と Markov の不等式で (337) 一行目が出る。

$f(s)=G_1(s-d)$ を $-L\le d\le\log D-\mathcal T/2$ で積分して得た重みを $g(s)$ とする。$\log\Lambda_I\ge\mathcal T$ で $g(\log H)=1-o(1)$ である。(339) を積分して $r=2,1,0$ を順に係数 $1,-2,1$ で合わせれば
$$
    \mathbb E[g(\log H)(N/\Lambda_I-1)^2]
        =o(1)+\mathbb E[g(\log H)N/\Lambda_I^2].
$$
最後の項で $g(s)e^s$ の積分には
$e^s G_1(s-d)=e^{d+1/2}G_1(s-d-1)$
を用いる。$e^{d+1/2}/D\le e^{-\mathcal T/2+1/2}$ なので (339) の $r=1$ をもう一度使って $o(1)$ となる。これで二行目を得る。第38章 §2 の近似により元の格子外を含む確率にも通る。(335) から $\mathcal T/s_j\to0$ であり、標準正規分布の連続性により一様に $\Pr(|\log\Lambda_I|<\mathcal T)=o(1)$。これで (337) が従う。

## 40.4　点の数を動かす

各 $p$ で $k$ を一つ増やしたとき、$\mathbb E\log M_p^j$ の差は $O(1/p)$ である。P では第36章 (311) の証明を使う。A では $k$ 球で空きが正である条件の下で、空きが $m$ なら確率 $m/p$ で一つ減る。$m\ge2$ での対数の減少は平均で高々 $2/p$。$m=1$ から空きがなくなるときは再び条件を付けるため、残りの確率 $1-\Pr(M_p^{\mathrm A}=1)/p$ で割る。この効果も
$$
     \Pr(M_p^{\mathrm A}=1)\cdot\mathbb E\log M_p^{\mathrm A}=O(1)
$$
だから $O(1/p)$。実際 $\lambda_p\le2$ なら平均対数が有界で、$\lambda_p>2$ なら確率が $O(1/\lambda_p)$、平均対数は $O(\log(1+\lambda_p))$ である。

従って $z=L^{100}$ を固定して
$$
       m_j(k+1)-m_j(k)=\ell+O(\log\ell)
$$
が全ての $k$ で成り立つ。$m_j(0)=0$ だから $k_j\sim\gamma L/\ell$。その付近で $B_v\sim\gamma L/\ell^4$、$s_j\gg\ell$ なので、(336) を $k_{\mathrm A}$ で使い $m_{\mathrm A}-m_{\mathrm P}$ を一歩の増加で割れば (338) の差が出る。同じ増加率で窓内の極限も従う。$\square$

**尺度の読み方。** $2/15<c<1$ なら (329) と (335) を合わせると
$$
       \left(\frac{\log T_1-m_j}{s_j},\ \frac{T_1}{H}\right)
          \ \Longrightarrow\ (\mathcal N(0,1),\operatorname{Exp}(1))
 \tag{340}
$$
で、右辺は独立である。(333) を標準化した有界 Lipschitz 関数に適用し、$\log(T_1/H)=O_{\Pr}(1)$ を使えばよい。配置を知らない状態では対数尺度で大きく揺れ、配置の空き数を測ると、この発散する部分を取り除ける。
