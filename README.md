# simplex-solver
Simplex Solver is an interactive web-based application for learning and solving Linear Programming Problems using the Simplex Method. It demonstrates step-by-step maximization, minimization through duality, simplex tableaus, pivot operations, and optimal solutions with practical mathematical examples.
 All arithmetic uses exact fractions, so there are no rounding errors.

## Files

| File | What it is |
|------|------------|
| `index.html` | The whole website: layout, styles and interface. |
| `simplex-engine.js` | The maths engine (no interface code). Exact BigInt fractions, simplex steps, dual method for minimization. |
| `README.md` | This file. |

`index.html` loads `simplex-engine.js` from the same folder, so keep the two files together.

## How to use

### Typing a problem in numbers
1. Choose a module: **Module 1** (maximization) or **Module 2** (minimization).
2. Set the number of variables and constraints with the + / − buttons.
3. Type the coefficients. Integers, decimals (`0.12`) and fractions (`3/4`) all work.
4. The solution appears and updates as you type, with every tableau and row operation.

### Typing a problem as a statement (theoretical / word problem)
1. In the "Load example" list, choose **✎ Theoretical problem (write a statement)…**.
2. Write the problem in words.
3. Claude turns it into variables, an objective and constraints, and the page solves it.

This step needs Claude. It works only when the page is opened inside the Claude app or website. Outside it, the page shows "Claude can't be reached" and you enter the equations by hand.

## Method used (classroom convention)

- Every `<=` constraint gets a slack variable `s1…sm`.
- Bottom row: `-c1, -c2, …, 0, …, 0, 1, 0`.
- Pivot column: the most negative entry in the bottom row.
- Ratio test: only strictly positive pivot-column entries are used; the smallest ratio picks the pivot row.
- Gauss-Jordan row operations make the pivot 1 and clear the rest of its column.
- Stop when the bottom row has no negative entries.
- **Minimization** uses the dual method: transpose the matrix, maximize the dual, then read the answer from the bottom row under the slack columns.

## Limits

- Maximization expects `<=` constraints with non-negative right-hand sides. A maximization problem with `>=` or `=` constraints needs the two-phase or Big-M method, which this tool does not do; it will say so.
- Up to 6 variables and 6 constraints in the editor.
- All variables are assumed `>= 0`.

## Running it on your own computer

Open `index.html` in a modern browser (the files must be in the same folder). An internet connection is needed to load the fonts, React, KaTeX and Plotly libraries from CDNs.

The Claude-powered word-problem step and saved history only work on the published Claude page, not from a local file.
