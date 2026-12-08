# 機械の算額 / sangaku-lab

算額（江戸時代に神社へ奉納された幾何の問題）のような「円がぴったり接し合う図」を機械に作らせ、
**答えがきれいな数になる問題だけを選び、その答えを厳密に証明する**。

*English summary.* Machine-generated *sangaku* (Japanese temple geometry problems about mutually tangent circles).
Starting from 24 base figures, the search places circles tangent to three existing objects (1,991 figures up to depth 3),
identifies the diameter of the smallest circle with PSLQ, and **proves** it exactly by reducing the defining relation
to zero in a tower of square-root extensions (1,303 proofs; SymPy's `simplify` turned out to be unsound for this).
For 1,253 problems it also writes a step-by-step Japanese solution with checked formulas, using Descartes' circle
theorem where it applies. An independent checker re-verifies tangency, containment and the answers. Details: `REPORT.md`.

- 見る・解く: `web/dist/index.html`（単一ファイル）。図をえらび、答えを見る、置いた順に見る。
- 結果と考察: `REPORT.md`

## しくみ

1. **作図**（`sangaku/search.py`）: 正方形・正三角形・3:4:5の直角三角形・円などの基本図（14種、`sangaku/figures.py`）から出発する。
   各手では、すでにある三つのもの（辺・線・弧・円・対称軸）に接する円を一つ置き、その図の対称性で写した円もまとめて置く。
2. **接円の公式**（`sangaku/geom.py`）: 直線や円への接し方は、(x, y, r, w=x²+y²−r²) について一次式になる。
   そのため三つ組ごとに二次方程式を一つ解けばよく、同じコードが浮動小数・mpmath・SymPy のどれでも動く。
3. **答えの同定**（`sangaku/analyze.py`）: 作図を60桁で再計算し、いちばん小さい円の直径を PSLQ で一次か二次の整数係数多項式の根として同定する。
4. **証明**（`sangaku/tower.py`）: 作図を「平方根の塔」（sᵢ² = Rᵢ の関係をもつ多項式環）でたどり直し、同定した多項式に直径を代入した式が零多項式に簡約されることを確かめる。恒等式しか使わないので、偽の証明は出ない（SymPy の `simplify` はこの用途では健全でなかった。REPORT 参照）。
5. **独立検査**（`tools/check.py`）: ソルバを使わない。出来上がった円の座標だけから、次のことを確かめる。
   - 図からはみ出す円、重なる円、線を横切る円がないこと。
   - どの円も三つ以上のものに接していること。
   - 答えの文字列が直径に一致すること。
   - 既知の算額（四分円の間の円 1/8・3/4、二つの中円の間の円 1/3、隅の円 3−2√2）を再発見すること。

## 再現

```
python3 -m venv .venv && .venv/bin/pip install numpy mpmath sympy
.venv/bin/python tools/run_all.py 3 results/depth3.json   # 作図・同定・証明
.venv/bin/python tools/reprove.py results/depth3.json      # 証明だけやり直す（16並列、約2分）
.venv/bin/python tools/check.py results/depth3.json        # 独立検査
.venv/bin/python tools/build_web.py results/depth3.json    # web/dist/index.html
node tools/e2e.mjs                                         # 実ブラウザ確認（Playwright）
```

## 作成について
この研究は、Claude Code（Anthropic の Claude）が自律的に設計・実装・検証しました。

## ライセンス
MIT（`LICENSE`）

