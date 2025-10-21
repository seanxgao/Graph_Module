# Graph Module — Character Tables from Symmetric Group Actions

## Project Background

This repository presents my original mathematical research from the **University of Washington WXML program (2023)**, conducted under the guidance of **Prof. Sara Billey**.  
The project develops new theoretical results on **character tables of permutation representations** and translates them into a practical, reproducible computational framework.

Originally written in **SageMath**, the work has been fully **restructured in pure Python using SymPy** for improved accessibility and transparency.

## Overview

This module implements algorithms from *“Character of Permutation Representations: Hypergraph-Based Vector Spaces under Symmetric Group Actions.”*  
It focuses on efficient computation of character tables and Specht module decompositions for hypergraph-based vector spaces, with future extensions planned for GPU acceleration.

## Features

- **Character Table Computation** – Compute character tables for \( V(k,n) \) modules (\( k \ge 2 \))  
- **Specht Module Decomposition** – Decompose \( V(k,n) \) into irreducible Specht modules  
- **Trivial Representation Multiplicity** – Calculate the multiplicity of the trivial representation  
- **Dual Theorem Implementation:**  
  - **Theorem 3.1** – Optimized formula for \( V(2,n) \)  
  - **Theorem 4.8** – General formulation for \( V(k,n) \), \( k \ge 2 \)  
- **Automatic Theorem Selection** – Chooses the correct theorem automatically based on \( k \)  
- **SymPy-Based Design** – Uses SymPy for efficient symbolic and combinatorial computation  
- **Clean and Extensible Codebase** – Modular, well-documented structure ready for extension


## Installation

### Prerequisites

- Python 3.7+
- NumPy
- SciPy
- SymPy (for optimal performance)

### Install Dependencies

```bash
pip install -r requirements.txt
```

## Quick Start

```python
from theorem_3_1 import V2N
from theorem_4_8 import VKN
from specht_decomposition import SpechtModuleDecomposer

# V(2,n) computations using Theorem 3.1
char_table = V2N.compute_character_table(3)
print(f"V(2,3) character table: {char_table}")  # [8, 4, 2]

# V(k,n) computations using Theorem 4.8
char_table_v3 = VKN.compute_character_table(3, 3)
print(f"V(3,3) character table: {char_table_v3}")

# Compute trivial representation multiplicity
trivial_mult = V2N.compute_trivial_multiplicity(3)
print(f"V(2,3) trivial multiplicity: {trivial_mult}")  # 4

# Specht module decomposition
decomposer = SpechtModuleDecomposer(quiet=True)
specht_multiplicities = decomposer.decompose_vkn(3, 3)
print(f"V(3,3) Specht multiplicities: {specht_multiplicities}")
```

## Demo

Run the Jupyter notebook demo to see the module in action:

```bash
jupyter notebook Graph_Module_Demo.ipynb
```

## API Reference

For complete API documentation, see [API_REFERENCE.md](API_REFERENCE.md).

### Core Functions

- `V2N.compute_character_table(n)`: Compute character table for V(2,n)
- `VKN.compute_character_table(n, k)`: Compute character table for V(k,n)
- `SpechtModuleDecomposer.decompose_vkn(n, k)`: Decompose V(k,n) into Specht modules
- `V2N.compute_orbit_classes(cycle_type)`: Implement Theorem 3.1
- `VKN.compute_orbit_classes(cycle_type, n, k)`: Implement Theorem 4.8

## Mathematical Background

### V(k,n) Modules

V(k,n) is a polynomial ring on binary variables indexed by k-subsets of [n], representing hypergraphs. The symmetric group $S_n$ acts on these hypergraphs by permuting vertices.

### Character Tables

The character of a permutation representation is given by:
$$\chi(\pi) = |\text{Fixed}(\pi)| = 2^{|\text{Class}(\pi)|}$$

where $|\text{Class}(\pi)|$ is the number of orbit classes under the group action.

### Theorems

#### Theorem 3.1
For V(2,n), the number of orbit classes is:
$$|\text{Class}(\pi)| = \sum_i \lfloor t_i/2 \rfloor + \sum_{i<j} \gcd(t_i, t_j)$$

#### Theorem 4.8
For general V(k,n), the number of orbit classes is:
$$|\text{Class}(\pi)| = \sum_{\tau \in A} \sum_{\varphi \in B} \frac{\prod_{j \in [m]} \varphi_j}{\text{lcm}_{j \in [m]} \varphi_j}$$

## Project Structure

```
Graph_Module/
├── theorem_3_1.py            # Theorem 3.1 implementation (V(2,n) optimized)
├── theorem_4_8.py            # Theorem 4.8 implementation (V(k,n) general)
├── partition_utils.py         # Partition utilities
├── sympy_implementation.py    # SymPy-based implementation
├── specht_decomposition.py    # Specht module decomposition
├── Graph_Module_Demo.ipynb    # Jupyter notebook demo
├── README.md                  # Project documentation
├── API_REFERENCE.md           # Complete API documentation
└── requirements.txt           # Dependencies
```