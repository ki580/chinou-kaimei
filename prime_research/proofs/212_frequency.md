# 212　個数の閾値を越える整数へ

## 212.1　増やす場合

第209章の $m\ge d$ で $b=m+C_6$ とする。$C_6$ は $C$ だけによる正定数で後で決める。
$$
 0\le(\sqrt{m+C_6}-\sqrt d)^2-(\sqrt m-\sqrt d)^2\le C_6 .
$$
従って $B=r+O_C(1)$、$B\ge r$ であり、$r_C$、$X$ の下限を最後に大きく取れば (1210) から第210章の全ての条件を満たす。評価 (1219)–(1220) の定数は $C_6$ の選び方によらない。$b+d+d_0\le2CB$ だけを使えばよいためである。よって
$$
 \mathbb E_W(S_E 1_{S_F=0})\ge\mathbb E_W S_E-\mathbb E_W S_E S_F
 \ge m+C_6-O_C(1).
$$
禁止対の両位置に素数が出る事象を $\mathcal T$ とする。小箱の直積を必要な分だけ選ぶ。小箱は分割なので直積同士は重ならない。禁止対が現れる確率は (1220) を足して
$$
 \Pr_W(\mathcal T)\ll_C
 d^2(z_E+h_E)^4 r^{-4}+r^{20}L^{-90}\ll_C B^{-2}.
$$
$\mathbb E_W S_E^2\ll_C B^2$ から $\mathbb E_W S_E 1_{\mathcal T}\ll_C1$。従って $C_6$ を十分大きく固定すれば
$$
 \mathbb E_W(S_E 1_{\{S_F=0\}\setminus\mathcal T})\ge m+2 .
$$
指定した事象全体を $\mathcal D$ とすると、この左辺は高々 $m+(\mathbb E_W S_E^2)^{1/2}\Pr_W(\mathcal D)^{1/2}$。よって $\Pr_W(\mathcal D)\gg_C B^{-2}$。

## 212.2　減らす場合

$F=\varnothing,\ m\le d$ では
$$
 \sqrt b=(\sqrt m-C_7/\sqrt r)_+
$$
とする。$d\le Cr$ なので、$B\ge r,\ B=r+O_C(1)$。先と同じく $C_7$ に独立に (1219) を使う。$m\ge1$ なら $r$ を十分大きくしたとき $m-b\ge C_7\sqrt{m/r}$。従って $C_7$ を十分大きく固定すれば $\mathbb E_W S_E\le m$ となる。このとき Markov により $\Pr_W(S_E\le m)\ge1/(m+1)\gg_C B^{-1}$。$m=0$ では $\mathbb E_W S_E\ll_C1/B$ だけで足りる。

## 212.3　整数に戻した個数

いずれの場合も (1221) で定めた上限内にあるものだけで $\Pr_W(\mathcal D)\gg_C B^{-2}$ が保たれる。(1218) と $\nu\sim 1/q$ を使えば、全整数を分母とした頻度を
$$
 \gg_C q^{-1} B^{-2}
    \exp\left(-C_4 e^B(1+\log^+(1/(Bd)))\right)
$$
とできる。全て $q$ の倍数であるため、分母をその数に取り直し、$r\le B=r+O_C(1)$ を用いれば (1211) を得る。$\square$

## 212.4　数値の読み方

例えば固定の $\lambda>0$、$q=1$、$E=[1,\lfloor\lambda\log X\rfloor]$、$F=\varnothing$ として $m\to\infty$ なら、$m\le R_*(v-1001\log v)$ の範囲で
$$
 -\log\Pr(S_E\ge m)
 \le C_\lambda\exp\left(\frac{m-2\sqrt{\lambda m}+\lambda}{R_*}\right).
 \tag{1226}
$$
固定長の平均値が $\lambda$ であることが、下界の二重指数の中の $\sqrt m$ の補正に寄与している。$\lambda\to0$ のときは (1211) の対数因子が効く。$m$ が固定で十分大きければ
$$
 \Pr(S_E\ge m)\ \ge\
  (\lambda m)^{C_8\exp(m/R_*)}
 \qquad (0<\lambda m<1/2)
 \tag{1227}
$$
となる。ここで $E$ は同じで、例えば $\lambda L\ge 2v^{1000}\exp(m/R_*)$ とする。$m$ が小さいときは目標値を固定の十分大きな数に上げ、$\lambda$ が小さすぎないときはより小さな固定の部分区間を使うことで、定数を増やした同じ形の下界を得る。

(1226) は確率の片側評価に過ぎない。独立な希少事象の Poisson 予想なら $-\log\Pr$ は $m\log(m/\lambda)-m+O_\lambda(\log m)$ 程度である。第208章との対応は、特定の観測と重みで得られる保証がなぜその予想に遠いかを考える手掛かりになる。
