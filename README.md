# Eight, not ten: an opposite-fibre covering counterexample

For the three-dimensional polytope B below, the least number of strictly smaller positive homothetic copies needed to cover it is 5. For the four-dimensional convex hull of B at height 0 and its point reflection −B at height 1, the least number is 8. This gives a negative answer to [Wu and Zhou, 2019, Problem 1.3](https://cdm.ucalgary.ca/article/view/62685). The question asks whether the count is always exactly twice the base count. Counts are over all positive scales strictly below one, with translations and without rotations. This is a specific counterexample, not a disproof of Hadwiger's general conjecture.

We use the standard equivalence to parallel illumination: a direction at a boundary point illuminates it if a short step along the direction enters the interior. For a polytope, this is equivalent to having strictly negative dot product against every active outward facet normal. The argument below gives both an upper and a lower bound for each count. Two separate exact computations checked the example; this is not a Lean formalization or an external review. Priority has not been established.

The ten vertices b0..b9, in order:
```
(51,0,0), (15,49,0), (-41,30,0), (-40,-28,0), (14,-47,0),
(50,0,50), (14,47,50), (-39,29,50), (-40,-28,50), (16,-47,50).
```
Let P have vertices (bi,0) and (−bi,1). All listed base and lift points are vertices (active normals full rank in exact replay). Directions here need not be unit length.

**Verification.** Both checks use exact arithmetic for verification. Run `python3 pentagon_lift_audit.py` from this folder (Python 3.10+, standard library only). The separate `check_opposite_fibre_global.py` replay uses SymPy for rational determinants and nullspaces. The directions displayed here are the second script’s directions; the standard-library checker uses separately found integer-scaled directions. For each d-tuple of points in a d-dimensional polytope, use the signed maximal minors of its difference matrix to compute a candidate normal; reject zero, check whether all points are on one side, and normalize integer normals. Every facet has d affinely independent vertices, so the deduplicated list is complete. Exact strict dot products with every active facet verify illumination. A finite list covers the boundary if it covers vertices: write any boundary point as a convex combination of vertices, and every supporting facet active at that point is active at each positively used vertex.

**c(B)=5.** Upper: the listed directions from the replay are
```
(1,3/4,-200), (-1,-1,1), (10,-7/2,1), (-10,10,1), (-10,10,-1).
```
Their respective covered indices are {5,6,7,8}, {0,1}, {2,3}, {0,4}, {5,9}.
Lower: ordinary directions covering bottom vertices need positive third coordinate; directions covering top vertices need negative third coordinate. Thus these lists are disjoint. Bottom incompatibility graph contains the odd cycle (0,2,4,1,3,0), requiring ≥3 directions. Top vertices (6,8,9) cannot all be illuminated by one direction, requiring ≥2. The six impossibility certificates are exact positive linear dependences among four incident outward normals for each pair/group (see `sympy-replay.txt` for a partition-by-partition check; `pentagon_lift_gordan.json` supplies separate certificates). Summing strictly negative dot products along a positive zero dependence would yield 0<0.

**c(P)=8.** Upper: four upward directions that cover all bottom vertices of P are
```
(3/2,17,-1267/2;1), (-52/5,-43/5,-94/5;1),
(10000,-7061/2,-1/2;1), (-10000,10000,-49;1).
```
Their respective covered original indices are {5,6,7,8,9}, {0,1}, {2,3}, {0,4}. Central reflection (x,t)↦(−x,1−t) gives four opposite directions for the top. Lower: bottom directions must have positive last coordinate; rescale to (a_i,1). If there are ≤3 a_i in R³, they lie in a proper affine hyperplane, so choose u≠0 such that u·a_i=c is the same for every i. Take B support points x± in horizontal directions ±u and let g=h_B(−u)−h_B(u). For (x+,0) to be illuminated, the supporting outward normal (u,−g) requires c<g. For (x−,0), (−u,g) requires c>g. Both needed, impossible. Thus at least four directions for bottom and, by symmetry and the opposing vertical sign, at least four for top.

Rechecked provenance: Wu–Zhou Thm 3.5 is a known upper bound and Thm 3.11 is the known separate strict nesting identity. The opposed full-dimensional bases in this example are not nested, and the new four-dimensional count is exact; it does not imply a broader solution or claim the recent Gemini paper needed this result.
