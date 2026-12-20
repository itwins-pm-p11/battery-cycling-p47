# Coin-cell cycling lab: handout

**The data are synthetic.** Where a question asks about "the cell", it means the simulated cell in the file, not a real one.
Run the notebook first (see `README.md`). Answer in your own file. Give units, and say which cell or table each number comes from.

## Part A. Reading the file

A1. Open `data/synthetic_coin_cells.csv` in a text editor. List the header lines you can use for the analysis, and say what each one is for.

A2. In the table, `Capacity [Ah]` starts again from 0 at each new step. What would go wrong if you took the largest `Capacity [Ah]` of a whole
cycle instead of the largest value within the charge step and within the discharge step?

A3. `Current [A]` is positive during both charge and discharge. How does the file tell you the direction? What would you have to change in the
code if a tester wrote discharge current as negative?

A4. The notebook stops with an error if time runs backwards in a channel. Give one other check you would add before trusting a file from a real tester, and say what it would catch.

## Part B. Specific capacity

B1. The active mass is given in milligrams, and a specific capacity is wanted in mAh/g. Write down the conversion from a capacity in Ah and a mass in mg, and show the units cancel.

B2. For `LFP-01`, calculate by hand the current in microamps (a) at 1C and (b) at C/10, using the C-rate reference in the header. Then compare (b) with the current in the table during the first charge of `LFP-01`.

B3. Suppose the mass of `LFP-02` were wrongly entered as 4.88 g instead of 4.88 mg. By what factor would its specific capacity be off? Would its coulombic efficiency change?

B4. Suppose the true active mass of a cell were 5 % lower than the value in the header. Which of these change, and by roughly how much: the specific capacity, the coulombic efficiency, the percentage of C/10 capacity kept at 2C? The tester set its currents in amps. What happens to the real C-rate in mA/g?

B5. A real coin cell's active mass is usually found by weighing a punched electrode and subtracting the foil. Give two ways this number can be off by a few percent.

## Part C. Coulombic efficiency

C1. Define the coulombic efficiency of a cycle. Which two numbers from the table do you divide?

C2. Plot or read the CE of cycle 1 for the four cells. Why is it lower than in later cycles, even for a healthy cell? Why does the flag rule leave cycle 1 out?

C3. Does any cycle of any cell have a CE above 100 %? If so, which? Give two explanations that could produce this in a real experiment, and say whether it matters for the decision in Part E.

C4. For each of the four cells, over the C/2 block (cycles 22 to 61), compute (a) the mean charge lost per cycle, meaning charge capacity minus discharge capacity in mAh/g, and (b) the capacity lost per cycle, meaning the slope of discharge capacity against cycle number. Give a small table. For each cell, which of (a) and (b) is larger, and by what factor? In a lithium-metal half cell, where could the charge that does not come back go? Do not read a mechanism into the ratio of (a) to (b) without further evidence: the two numbers measure different things.

## Part D. Rate capability

D1. Which cycles hold the rate test? How did the notebook decide which cycle belongs to which C-rate, and why does it check the result?

D2. For each cell, what percentage of its own C/10 capacity does it keep at C/2, 1C and 2C? Which cell has the best rate capability, and which the worst?

D3. Cycles 19 to 21 return to C/10. What does the comparison between those cycles and the first C/10 cycles tell you that the 2C number does not?

D4. Does the rate test alone identify the bad cell? Justify with numbers from the tables.

D5. Name two physical reasons capacity drops at high rate in a coin cell.

## Part E. Flagging the bad cell

E1. State the rule used in the notebook in one sentence. Which cell does it flag, and which of the two criteria does it fail?

E2. For each criterion, give the lowest and highest threshold that still separates the flagged cell from the other three. Show the four values you used.

E3. The notebook compares the mean CE of the C/2 block with a threshold. Would the rule change if you used the mean CE over all 61 cycles? Over only the first 10 cycles of the C/2 block? Test it.

E4. Write a rule of your own that uses a different quantity (for example the fade per cycle, or the CE of single cycles). Say what your thresholds are and why, apply it, and compare its answer with the notebook's.

E5. With four cells, you cannot tell a bad cell from normal cell-to-cell variation. What would you need before putting a threshold in a report about real cells?

## Part F. Reflection

F1. Give three things about this data set that make it easier than real data.

F2. What would you do first if you got a real tester export and one cell's capacity jumped to twice its normal value in a single cycle?

F3. What would you include in a short methods note so that someone else could repeat your analysis?

## What to hand in

Your answers, the `outputs/` folder or the executed notebook, and one sentence saying which cell you flagged and why.
