import numpy as np
import matplotlib.pyplot as plt
from typing import Callable

def NR_(f:Callable,f_:Callable,x0:float,n_iters:int = 100,tol:float=1e-10):

    x = x0
    iters = 0
    for _ in range(n_iters):
        iters+=1
        if np.abs(f(x)) < tol:
            break

        x = x - f(x) / f_(x)
       
    print(f"Converged in {iters}")
    return x


if __name__ == "__main__":

    f = lambda x: x**2 - 2
    f_ = lambda x: 2*x 

    root = NR_(f,f_,1,n_iters=5000,tol=1e-6)

    print(root)
