# Graph Module API Reference

This document provides a comprehensive reference for all functions and classes in the Graph Module.

## Overview

The Graph Module implements algorithms for computing character tables and Specht module decompositions for V(k,n) modules under symmetric group actions, based on the paper "Character of permutation representations: Hypergraph-based Vector Spaces under Symmetric Group Actions".

## Core Classes

### V2N Class (Theorem 3.1 Implementation)

The main class for V(2,n) module computations using Theorem 3.1.

#### Methods

##### `compute_character_table(n: int) -> np.ndarray`
Compute the character table for V(2,n) using Theorem 3.1.
- **Parameters:**
  - `n` (int): The size parameter for V(2,n)
- **Returns:** 
  - `np.ndarray`: Character table as array of integers
- **Example:**
  ```python
  char_table = V2N.compute_character_table(3)  # Returns [8, 4, 2] for V(2,3)
  ```

##### `compute_trivial_multiplicity(n: int) -> int`
Compute the multiplicity of the trivial representation in V(2,n).
- **Parameters:**
  - `n` (int): The size parameter for V(2,n)
- **Returns:**
  - `int`: Multiplicity of the trivial representation
- **Example:**
  ```python
  trivial_mult = V2N.compute_trivial_multiplicity(3)  # Returns 4
  ```

##### `compute_orbit_classes(cycle_type: List[int]) -> int`
Compute the number of orbit classes using Theorem 3.1 formula.
- **Parameters:**
  - `cycle_type` (List[int]): The cycle type representing the permutation type
- **Returns:**
  - `int`: Number of orbit classes according to Theorem 3.1
- **Example:**
  ```python
  orbit_classes = V2N.compute_orbit_classes([2, 1, 1])  # Returns 4
  ```

### VKN Class (Theorem 4.8 Implementation)

The main class for V(k,n) module computations using Theorem 4.8.

#### Methods

##### `compute_character_table(n: int, k: int) -> np.ndarray`
Compute the character table for V(k,n) using Theorem 4.8.
- **Parameters:**
  - `n` (int): The size parameter for V(k,n)
  - `k` (int): The parameter k for V(k,n)
- **Returns:** 
  - `np.ndarray`: Character table as array of integers
- **Example:**
  ```python
  char_table = VKN.compute_character_table(3, 3)  # Returns [2, 2, 2] for V(3,3)
  ```

##### `compute_trivial_multiplicity(n: int, k: int) -> int`
Compute the multiplicity of the trivial representation in V(k,n).
- **Parameters:**
  - `n` (int): The size parameter for V(k,n)
  - `k` (int): The parameter k for V(k,n)
- **Returns:**
  - `int`: Multiplicity of the trivial representation
- **Example:**
  ```python
  trivial_mult = VKN.compute_trivial_multiplicity(3, 3)  # Returns 2
  ```

##### `compute_orbit_classes(cycle_type: List[int], n: int, k: int) -> int`
Compute the number of orbit classes using Theorem 4.8 formula.
- **Parameters:**
  - `cycle_type` (List[int]): The cycle type representing the permutation type
  - `n` (int): The size parameter
  - `k` (int): The parameter k for V(k,n)
- **Returns:**
  - `int`: Number of orbit classes according to Theorem 4.8
- **Example:**
  ```python
  orbit_classes = VKN.compute_orbit_classes([2, 1, 1], 4, 3)  # Returns 5
  ```

### SpechtModuleDecomposer Class

The main class for Specht module decomposition.

#### Methods

##### `__init__(self, verbose: bool = True, quiet: bool = False)`
Initialize the SpechtModuleDecomposer instance.
- **Parameters:**
  - `verbose` (bool): Enable verbose logging output
  - `quiet` (bool): Suppress all output (overrides verbose)
- **Returns:** None

##### `decompose_v2n(self, n: int) -> np.ndarray`
Decompose V(2,n) into Specht modules using Theorem 3.1.
- **Parameters:**
  - `n` (int): The size parameter for V(2,n)
- **Returns:**
  - `np.ndarray`: Array of multiplicities for each Specht module
- **Example:**
  ```python
  decomposer = SpechtModuleDecomposer()
  decomposition = core.decompose_specht_modules(3)  # Returns [0, 2, 4]
  ```

## Utility Classes

### PartitionUtils Class

### TheoremImplementations Class

Implementation of mathematical theorems from the paper.

#### Static Methods

##### `theorem_3_1_class_pi(partition: List[int]) -> int`
Implement Theorem 3.1: $|\text{Class}(\pi)|$ formula for V(2,n).
- **Formula:** $|\text{Class}(\pi)| = \sum_i \lfloor t_i/2 \rfloor + \sum_{i<j} \gcd(t_i, t_j)$
- **Parameters:**
  - `partition` (List[int]): The partition representing the cycle type
- **Returns:**
  - `int`: Number of loops (orbit classes) according to Theorem 3.1
- **Example:**
  ```python
  loops = TheoremImplementations.theorem_3_1_class_pi([2, 1])  # Returns 2
  ```

##### `theorem_4_8_class_pi(partition: List[int], n: int, k: int = 2) -> int`
Implement Theorem 4.8: $|\text{Class}(\pi)|$ formula for V(k,n).
- **Formula:** $|\text{Class}(\pi)| = \sum_{\tau \in A} \sum_{\varphi \in B} \frac{\prod_{j \in [m]} \varphi_j}{\text{lcm}_{j \in [m]} \varphi_j}$
- **Parameters:**
  - `partition` (List[int]): The partition representing the cycle type lambda = {t1, t2, ..., tm}
  - `n` (int): The size parameter
  - `k` (int): The parameter k for V(k,n) (default: 2)
- **Returns:**
  - `int`: Number of loops (orbit classes) according to Theorem 4.8
- **Example:**
  ```python
  loops = TheoremImplementations.theorem_4_8_class_pi([2, 1], 3)  # Returns 2
  ```

##### `compute_character_table_with_reversed_order(n: int) -> Tuple[List[List[int]], List[int]]`
Compute character table using reversed partition order (like original notebook).
- **Parameters:**
  - `n` (int): The size parameter
- **Returns:**
  - `Tuple[List[List[int]], List[int]]`: (partitions_in_reversed_order, character_values)
- **Example:**
  ```python
  partitions, chars = TheoremImplementations.compute_character_table_with_reversed_order(3)
  # Returns ([[1, 1, 1], [2, 1], [3]], [8, 4, 2])
  ```

#### Helper Methods

##### `_generate_weak_compositions(k: int, m: int) -> List[List[int]]`
Generate all weak compositions of k into m parts.
- **Parameters:**
  - `k` (int): The number to partition
  - `m` (int): The number of parts
- **Returns:**
  - `List[List[int]]`: List of all weak compositions
- **Example:**
  ```python
  comps = TheoremImplementations._generate_weak_compositions(2, 2)
  # Returns [[0, 2], [1, 1], [2, 0]]
  ```

##### `_generate_strong_compositions(t: int, tau: int) -> List[List[int]]`
Generate all strong compositions of t into tau parts.
- **Parameters:**
  - `t` (int): The total sum
  - `tau` (int): The number of parts
- **Returns:**
  - `List[List[int]]`: List of all strong compositions
- **Example:**
  ```python
  comps = TheoremImplementations._generate_strong_compositions(3, 2)
  # Returns [[1, 2], [2, 1]]
  ```

##### `_find_representative(composition: List[int]) -> tuple`
Find the representative of an equivalence class under cyclic shifts.
- **Parameters:**
  - `composition` (List[int]): The composition to find representative for
- **Returns:**
  - `tuple`: The representative (lexicographically smallest cyclic shift)
- **Example:**
  ```python
  rep = TheoremImplementations._find_representative([1, 2, 3])
  # Returns (1, 2, 3) - the lexicographically smallest cyclic shift
  ```

## Partition Utilities (`graph_module.partition_utils`)

### PartitionUtils Class

Utility class for partition-related computations.

#### Static Methods

##### `generate_partitions(n: int) -> List[List[int]]`
Generate all integer partitions of n.
- **Parameters:**
  - `n` (int): The integer to partition
- **Returns:**
  - `List[List[int]]`: List of all partitions
- **Example:**
  ```python
  partitions = PartitionUtils.generate_partitions(3)
  # Returns [[3], [2, 1], [1, 1, 1]]
  ```

##### `partition_to_multiplicities(partition: List[int]) -> Dict[int, int]`
Convert a partition to a dictionary of multiplicities.
- **Parameters:**
  - `partition` (List[int]): List representing a partition
- **Returns:**
  - `Dict[int, int]`: Dictionary mapping part size to multiplicity
- **Example:**
  ```python
  mults = PartitionUtils.partition_to_multiplicities([2, 2, 1])
  # Returns {2: 2, 1: 1}
  ```

##### `conjugacy_class_size(partition: List[int], n: int) -> int`
Compute the size of the conjugacy class corresponding to a partition.
- **Formula:** n! / (product of (cycle_size^multiplicity * multiplicity!))
- **Parameters:**
  - `partition` (List[int]): The partition representing the cycle type
  - `n` (int): The size of the symmetric group
- **Returns:**
  - `int`: Size of the conjugacy class
- **Example:**
  ```python
  size = PartitionUtils.conjugacy_class_size([2, 1], 3)  # Returns 3
  ```

##### `gcd_table(n: int) -> np.ndarray`
Create a GCD table for efficient computation.
- **Parameters:**
  - `n` (int): Maximum size for the table
- **Returns:**
  - `np.ndarray`: n x n numpy array where entry (i,j) is gcd(i+1, j+1)
- **Example:**
  ```python
  table = PartitionUtils.gcd_table(3)
  # Returns [[1, 1, 1], [0, 1, 1], [0, 0, 1]]
  ```

##### `compute_loops_v2n(n: int, partition: List[int]) -> int`
Compute the number of loops for V(2,n) given a partition.
- **Formula:** $|\text{Class}(\pi)| = \sum_{i=1}^m \lfloor t_i/2 \rfloor + \sum_{1 \leq j < k \leq m} \gcd(t_j, t_k)$
- **Parameters:**
  - `n` (int): The size parameter
  - `partition` (List[int]): The partition representing the cycle type
- **Returns:**
  - `int`: Number of loops (orbit classes)
- **Example:**
  ```python
  loops = PartitionUtils.compute_loops_v2n(3, [2, 1])  # Returns 2
  ```

## Character Module (`graph_module.character_module`)

### CharacterComputer Class

Class for computing character tables and related operations.

#### Methods

##### `compute_character_table(self, n: int) -> np.ndarray`
Compute character table for V(2,n).
- **Parameters:**
  - `n` (int): The size parameter
- **Returns:**
  - `np.ndarray`: Character table
- **Example:**
  ```python
  computer = CharacterComputer()
  table = computer.compute_character_table(3)  # Returns [8, 4, 2]
  ```

### VknCharacterComputer Class

Class for computing character tables for general V(k,n) modules.

#### Methods

##### `compute_character_table_vkn(self, k: int, n: int) -> np.ndarray`
Compute character table for V(k,n).
- **Parameters:**
  - `k` (int): The hypergraph parameter
  - `n` (int): The size parameter
- **Returns:**
  - `np.ndarray`: Character table
- **Example:**
  ```python
  computer = VknCharacterComputer()
  table = computer.compute_character_table_vkn(2, 3)  # Returns [8, 4, 2]
  ```

## SageMath Alternative (`graph_module.sage_alternative`)

### Alternative Implementations

When SageMath is not available, the module provides alternative implementations:

#### `Partitions(n)`
Alternative implementation of SageMath's Partitions function.
- **Parameters:**
  - `n` (int): The integer to partition
- **Returns:**
  - `List[List[int]]`: List of all partitions
- **Example:**
  ```python
  partitions = Partitions(3)  # Returns [[3], [2, 1], [1, 1, 1]]
  ```

#### `SymmetricGroup(n)`
Alternative implementation of SageMath's SymmetricGroup function.
- **Parameters:**
  - `n` (int): The size of the symmetric group
- **Returns:**
  - `SymmetricGroup`: Symmetric group object
- **Example:**
  ```python
  G = SymmetricGroup(3)
  ```

#### `SymmetricGroupRepresentation(partition, 'specht')`
Alternative implementation of SageMath's SymmetricGroupRepresentation function.
- **Parameters:**
  - `partition`: The partition
  - `'specht'`: The representation type
- **Returns:**
  - `SymmetricGroupRepresentation`: Representation object
- **Example:**
  ```python
  rep = SymmetricGroupRepresentation([2, 1], 'specht')
  ```

## Convenience Functions

### `decomposition(n: int, verbose: bool = True) -> np.ndarray`
Convenience function for backward compatibility.
- **Parameters:**
  - `n` (int): The size parameter
  - `verbose` (bool): Enable verbose output
- **Returns:**
  - `np.ndarray`: Specht module decomposition
- **Example:**
  ```python
  result = decomposition(3)  # Returns [0, 2, 4]
  ```

### `charactertable(n: int, verbose: bool = True) -> np.ndarray`
Convenience function for computing character tables.
- **Parameters:**
  - `n` (int): The size parameter
  - `verbose` (bool): Enable verbose output
- **Returns:**
  - `np.ndarray`: Character table
- **Example:**
  ```python
  table = charactertable(3)  # Returns [8, 4, 2]
  ```

### `multoftrivial(n: int, verbose: bool = True) -> int`
Convenience function for computing trivial multiplicity.
- **Parameters:**
  - `n` (int): The size parameter
  - `verbose` (bool): Enable verbose output
- **Returns:**
  - `int`: Trivial representation multiplicity
- **Example:**
  ```python
  mult = multoftrivial(3)  # Returns 4
  ```

## Usage Examples

### Basic Usage

```python
from theorem_3_1 import V2N
from theorem_4_8 import VKN
from specht_decomposition import SpechtModuleDecomposer

# V(2,n) computations using Theorem 3.1
char_table = V2N.compute_character_table(3)
print(f"V(2,3) character table: {char_table}")  # [8, 4, 2]

trivial_mult = V2N.compute_trivial_multiplicity(3)
print(f"V(2,3) trivial multiplicity: {trivial_mult}")  # 4

# V(k,n) computations using Theorem 4.8
char_table_v3 = VKN.compute_character_table(3, 3)
print(f"V(3,3) character table: {char_table_v3}")

# Specht module decomposition
decomposer = SpechtModuleDecomposer(quiet=True)
specht_multiplicities = decomposer.decompose_vkn(3, 3)
print(f"V(3,3) Specht multiplicities: {specht_multiplicities}")
```

### Using Theorem Implementations

```python
from partition_utils import PartitionUtils

# Test Theorem 3.1
loops_3_1 = TheoremImplementations.theorem_3_1_class_pi([2, 1])
print(f"Theorem 3.1 result: {loops_3_1}")  # 2

# Test Theorem 4.8
loops_4_8 = TheoremImplementations.theorem_4_8_class_pi([2, 1], 3)
print(f"Theorem 4.8 result: {loops_4_8}")  # 2
```

### Using Partition Utilities

```python
from partition_utils import PartitionUtils

# Generate partitions
partitions = PartitionUtils.generate_partitions(3)
print(f"Partitions: {partitions}")  # [[3], [2, 1], [1, 1, 1]]

# Compute conjugacy class size
size = PartitionUtils.conjugacy_class_size([2, 1], 3)
print(f"Conjugacy class size: {size}")  # 3
```

## Error Handling

The module includes comprehensive error handling:

- **SageMath Import Errors**: Automatically falls back to alternative implementations
- **Invalid Input**: Raises appropriate exceptions with descriptive messages
- **Computation Errors**: Logs warnings and provides fallback behavior

## Performance Notes

- The module is optimized for small to medium values of n (typically n <= 10)
- Large computations may take significant time due to the combinatorial nature of the algorithms
- Memory usage scales with the number of partitions and compositions

## Dependencies

- **NumPy**: For numerical computations
- **SciPy**: For special functions (comb, factorial)
- **Math**: For basic mathematical operations
- **SageMath** (optional): For advanced combinatorial functions

## License

This module implements algorithms from the paper "Character of permutation representations: Hypergraph-based Vector Spaces under Symmetric Group Actions" by Sean Gao.
