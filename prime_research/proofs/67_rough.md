# 67　任意の配置の桁と、有界個の素因数を持つ整数

## 67.1　固定比率の篩

$x$ は $N$ 個の二進桁のうち $|J|\ge\delta N$ 個が独立一様、他は固定。固定整数を加えてもよい。各奇素数 $p\le y=e^{\alpha N}$ で $d$ 個以下の禁止剰余 $R_p$ を指定する。$d$ は固定。全剰余を禁止した場合は通過確率が 0 と分かるので除く。
$$
 V(y)=\prod_{3\le p\le y}\left(1-\frac{|R_p|}{p}\right).
$$
積の添字は素数に限る。

**定理67.** 任意の $\epsilon>0$ に対して $\alpha_0(\delta,d,\epsilon)>0$ があり、十分大きい $N$、$0<\alpha\le\alpha_0$ で
$$
 \left|
 \frac{\Pr_J(x\bmod p\notin R_p\quad\forall\,3\le p\le y)}{V(y)}-1
 \right|\le\epsilon.
 \tag{529}
$$
$\alpha$ は小さい正の定数でよい。第63章と違い、ここでは指定された禁止剰余の全通過だけを扱う。全記録の全変動距離は別問題である。

### 各段の上界と下界

第66章の段を使う。小さい素数群では正確な通過指示関数 $U_0$ を使い、その全周期平均を $v_0$ とする。$E_p$ を禁止剰余に当たる指示関数とする。段 $i\ge1$ の正確な通過指示関数を $T_i$、全周期平均を $v_i=\prod_{p\in I_i}(1-|R_p|/p)$ とする。第61章と同じく
$$
 U_i=\sum_{\substack{S\subset I_i\\ |S|\le K_i}}(-1)^{|S|}\prod_{p\in S}E_p,\qquad
 W_i=\sum_{\substack{S\subset I_i\\ |S|=K_i+1}}\prod_{p\in S} E_p,\qquad K_i=2s(i+1)
$$
とする。$s$ は大きい固定整数。包除の上下から $0\le T_i\le U_i$、$U_i-T_i\le W_i$。$U_i,W_i$ の全周期平均を $u_i,w_i$ とすると
$$
 1\le u_i/v_i\le1+\epsilon_i,\qquad w_i/v_i\le\epsilon_i,\qquad
 \epsilon_i=C_d\,C_d^{K_i+1}/(K_i+1)! .
$$
$\sum_{p\in I_i}1/p$ が有界であり、$v_i$ は正定数以上であることによる。従って $\sum_{i\ge1}\epsilon_i$ は $s$ を大きく選べばいくらでも小さくできる。
$$
 U_0\prod_i U_i-U_0\sum_i W_i\prod_{j\ne i}U_j
 \le U_0\prod_i T_i\le U_0\prod_i U_i .
 \tag{530}
$$
左の不等式は一因子ずつ置き換えて差を足せば得られる。全ての添字 $i,j$ はここでは 1 以上。

### Fourier 誤差の加算

(530) の各辺を $V(y)$ で割る。全周期の定数係数は左右とも $1+O(\sum_i\epsilon_i)$。非定数係数で分母 $q$ に現れる素数のうち段 $i$ にあるものを $S_i$ とする。$S_i\ne\varnothing$ なら $U_i/v_i,W_i/v_i$ の該当する係数は両方とも
$$
 \le v_i^{-1}\prod_{p\in S_i}(d/p)
             \prod_{p\in I_i}(1+d/p)
 \le A_d^{|S_i|}\Big/\prod_{p\in S_i}p
$$
と絶対値で抑えられる。$U_0/v_0$ についても、各素数で同じ形の上界が出る。$W_i$ が入る項の和で、$S_i=\varnothing$ の添字の重みは総和 $O(\sum_i\epsilon_i)$、$S_i\ne\varnothing$ の添字は高々 $\omega(q)$ 個。従って左右いずれでも $q>1$ の係数は $C_d^{\omega(q)}/q$ 以下であり、各段の分母の素因数は $K_i+1$ 個以下である。

$x$ の特性関数の絶対値は $e^{-2D_J}$ 以下。定理66 を $K_i+1$ の上限で用いると
$$
 \Pr_J(\text{全通過})/V(y)
 =1+O_d\left(\sum_i\epsilon_i\right)+O_{\delta,d,s}(\sqrt\alpha+N^{-c}).
 \tag{531}
$$
$s$ の後に $\alpha_0$ を選べば (529) が従う。$\square$

## 67.2　有界個の素因数の同時出現

$X=2^N,\ X\le x<2X$。整数 $h_1,\ldots,h_d\in[-X/2,AX]$、$A$ 固定。$h_i$ が各素数で全剰余を覆うことがないとする。$x+h_i$ の全てを奇数にできるよう下位一桁を固定する。もともと固定されていた場合にはそれが一致することを必要とする。残った自由桁数を $m\ge\delta N$ とする。

**系67a.** ある固定整数 $R=R(\delta,d,A)$ と定数 $c_{\delta,d,A}>0$ があり、どの桁配置でも
$$
 \#\{x:\ \Omega(x+h_i)\le R\ \text{ for all }i\}
 \ \ge c_{\delta,d,A}\,2^m N^{-d}.
 \tag{532}
$$
$\Omega$ は素因数を重複込みで数える。$x$ は上の桁条件を満たすものだけを数える。さらにこれらの点では全素因数を $X^\beta$ 以上とできる。$\beta=\alpha/(\log2)>0$ は固定。

**証明。** $\epsilon=1/2$ として定理67 を使い、$R_p=\{-h_1,\ldots,-h_d\}\bmod p$ とする。積は $p\le2d$ の有限個を分けると Mertens の積により $\gg_d (\log y)^{-d}$。いずれも $X/2\le x+h_i\le(2+A)X$ であり、全ての素因数が $e^{\alpha N}$ を越えるなら $\Omega(x+h_i)\le\log((2+A)X)/(\alpha N)$。右辺の天井の一様上界でよい。$\square$

**例。** 下位一桁が 1 で、残りの 99% を任意に指定する。十分大きい桁数ではどんな指定についても、そこから得られる $x$ と $x+2$ の両方が有界個の大きな素因数しか持たない例が指数個ある。$R$ が 1、あるいは 2 で足りるという結果は得ていない。存在を保証する定数の依存は証明上極めて大きく、小さい桁数での出現を (532) の数値で保証する用途には向かない。
