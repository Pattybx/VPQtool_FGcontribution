This repository contains the R code used to analyse the complementation of food groups in high-protein quality meals.
Meal pairs were generated using a pairwise iteration technique across meals consumed by participants. Food group contributions to protein and IAA content were calculated and used to construct weighted food-group pairings
The data input "combo_perg" shows the nutrient composition of foods within meal pairs and are expressed per gram of food
The analysis proceeds through the steps: 
Calculation of requirement-weighted IAA index, summed to a relative IAA contribution score,
Aggregation by food group for protein and IAA contributions for each partner of the meal pair, 
Assignment of food group contributions based on both protein intake and protein quality,
Combination of the two scores using the geometric mean,
Food groups from both meals are paired and weighted by the product of their contribution scores, 
Directional pairing is used where each pairing is represented in both directions so that each food group is evaluated as a reference partner
