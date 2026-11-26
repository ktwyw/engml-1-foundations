# A 14-week syllabus

The 18 lectures fit a semester of 14 weeks with one lecture and one computing session a week. In
the weeks with two notebooks, the first is the lecture and the second is worked in the computing
session.

**For whom.** Students in the second or third year of a chemical, materials or process
engineering degree, and practising engineers and laboratory scientists who want to start using
data-driven models. No programming experience is assumed.

**Prerequisites.** First-year calculus, general chemistry with some thermodynamics, and the basic
operations of matrix algebra.

| Week | Subject | Lectures |
|:-:|---|---|
| 1 | Variables, units and a table of compounds | 0 |
| 2 | Arrays in place of loops and spreadsheets | 1 |
| 3 | Matrices, broadcasting and linear systems | 2 |
| 4 | Exploring laboratory data; outliers | 3 |
| 5 | Dimensions and dimensional homogeneity | 4 |
| 6 | The Buckingham Π theorem | 5 |
| 7 | Corresponding states | 6 |
| 8 | Scaling of features; data leakage and validation splits | 7, 8 |
| 9 | Molecules as graphs | 9 |
| 10 | Topological and spectral descriptors | 10 |
| 11 | Least squares and structure–property models; polynomial fits | 11, 12 |
| 12 | Collinearity; ridge regression and its penalty | 13, 14 |
| 13 | Lasso and elastic net; logistic regression | 15, 16 |
| 14 | Capstone project | 17 |

## A suggested assessment

- **Weekly notebooks (35 %).** The three exercises of each lecture, handed in as an executed
  notebook. The exercises end in `assert` statements, so a submission can be checked by running it
  in a fresh kernel; the written interpretation is marked by hand.
- **Practical examination in week 8 (25 %).** On data not seen before: derive the dimensionless
  groups of a problem from its dimensional matrix, test a correlation against a held-out family of
  compounds, and state what the test does and does not show.
- **Capstone project with an oral examination (40 %).** A structure–property model built on the
  pattern of Lecture 17, with a 15-minute explanation at the board of one method used in it.

## On the use of AI assistants

The exercises of this course can be completed by an AI assistant. The assessment above is designed
with that in mind: the weight is on the verification of results, on the interpretation of an
output, and on explaining a method in person. A useful rule for students is the one this
book applies to itself: a number in a report must be traceable to an output, and a claim must be
checked against something independent of the code that produced it.
