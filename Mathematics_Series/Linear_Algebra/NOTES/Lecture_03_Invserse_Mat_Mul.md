# Matrix Multiplication and Inverse
- I don't know if this chapter even need notes but I think Prof. Strang has some subtle technicalities for the multiplication itself.

$C_{ij} = A_{ij}*B_{ji}$ 

or more generally 

$C_{ij} = \sum _ {k=0} ^ {k=n}A_{ik}*B_{ki}$

- of course multiplication implies that A is $m \times n$ and B is $n \times q$
- If we think of matrix multiplication as a series of matrix and vector multiplication we can think that the columns of $C$ arrive correspondingly by the multiplication of $A$ and respective columns of $B$
  - which can be said otherwise that the columns of $C$ are the combinations of the columns of $A$ 
  - and the columns of $B$ define the combinations
  - Similarly the rows of $C$ are the combinations of the rows of $B$ defined by $A$

## Block Multiplication (foreshadow to Titled Multiplication in Practice)
- After dividing a very big matrix into uniform (or non uniform, I am not sure), 
  - we can multiply the blocks using the standard procedure of row times columns
- 

## Inverse (only confied to Square matrices for now)
- NOT ALL (SQUARE) MATRICES HAVE INVERSE.

$\begin{aligned}
A^{-1}A = AA^{-1} = I
\end{aligned}$

- for square matrices, left inverse is also the right inverse
- the condition for invertibility if stated by determinant is that it should have $det(A) > 0$ which can be alternatively shown to be equivalent to $Ax=0$ having a non-trivial solution
  - The second condition implies that some combination of its columns equal 0
  - which implies that it's columns are linearly dependent, that is to say the column space is not full rank 
-  

## Gauss-Jordan Method to find Inverse of a matrix
$\begin{aligned}
   \begin{bmatrix} 1 && 3 \\ 2 && 7 \end{bmatrix}
\begin{bmatrix} a && c \\ b && d \end{bmatrix} = \begin{bmatrix} 1 && 0\\ 0 && 1 \end{bmatrix}
\end{aligned}$

- to solve for the second matrix all we need to do is augment the identity to the first matrix and perform row or column operations simultaneously 
- 





