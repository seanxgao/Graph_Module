"""
Graph Module - Partition Utilities

This module provides utilities for working with integer partitions,
compositions, and related combinatorial structures used in the
V(k,n) module computations.

Based on the paper: "Character of permutation representations: 
Hypergraph-based Vector Spaces under Symmetric Group Actions"

Author: Sean Gao
"""

import numpy as np
import scipy.special as sp
from typing import List, Dict, Tuple
import math


class PartitionUtils:
    """
    Utility class for partition-related computations.
    
    This class provides methods for:
    1. Generating integer partitions
    2. Computing partition statistics
    3. Working with compositions
    4. Computing conjugacy class sizes
    """
    
    @staticmethod
    def generate_partitions(n: int) -> List[List[int]]:
        """
        Generate all integer partitions of n.
        
        Args:
            n: The integer to partition
            
        Returns:
            List of partitions, each represented as a list of integers
        """
        if n == 0:
            return [[]]
        if n == 1:
            return [[1]]
        
        partitions = []
        
        def _generate_partitions_rec(target: int, max_part: int, current: List[int]):
            if target == 0:
                partitions.append(current[:])
                return
            
            for part in range(min(max_part, target), 0, -1):
                current.append(part)
                _generate_partitions_rec(target - part, part, current)
                current.pop()
        
        _generate_partitions_rec(n, n, [])
        return partitions
    
    @staticmethod
    def partition_to_multiplicities(partition: List[int]) -> Dict[int, int]:
        """
        Convert a partition to a dictionary of multiplicities.
        
        Args:
            partition: List representing a partition
            
        Returns:
            Dictionary mapping part size to multiplicity
        """
        # Use numpy for vectorized counting
        partition_array = np.array(partition)
        unique_values, counts = np.unique(partition_array, return_counts=True)
        return dict(zip(unique_values, counts))
    
    @staticmethod
    def conjugacy_class_size(partition: List[int], n: int) -> int:
        """
        Compute the size of the conjugacy class corresponding to a partition.
        
        This implements the formula: n! / (product of (cycle_size^multiplicity * multiplicity!))
        
        Args:
            partition: The partition representing the cycle type
            n: The size of the symmetric group
            
        Returns:
            Size of the conjugacy class
        """
        multiplicities = PartitionUtils.partition_to_multiplicities(partition)
        
        # Use numpy for vectorized computation
        cycle_sizes = np.array(list(multiplicities.keys()))
        mults = np.array(list(multiplicities.values()))
        
        # Vectorized computation: cycle_size^multiplicity * multiplicity!
        powers = np.power(cycle_sizes, mults)
        factorials = sp.factorial(mults)
        denominator = np.prod(powers * factorials)
        
        return math.factorial(n) // int(denominator)
    
    @staticmethod
    def gcd_table(n: int) -> np.ndarray:
        """
        Create a GCD table for efficient computation.
        
        Args:
            n: Maximum size for the table
            
        Returns:
            n x n numpy array where entry (i,j) is gcd(i+1, j+1)
        """
        # Use numpy for vectorized GCD computation
        i_indices = np.arange(1, n + 1).reshape(-1, 1)
        j_indices = np.arange(1, n + 1).reshape(1, -1)
        return np.gcd(i_indices, j_indices)
    
    @staticmethod
    def compute_loops_v2n(n: int, partition: List[int]) -> int:
        """
        Compute the number of loops for V(2,n) given a partition.
        
        This implements the formula from the paper:
        $|\\text{Class}(\\pi)| = \\sum_{i=1}^m \\lfloor t_i/2 \\rfloor + \\sum_{1 \\leq j < k \\leq m} \\gcd(t_j, t_k)$
        
        Args:
            n: The size parameter
            partition: The partition representing the cycle type
            
        Returns:
            Number of loops (orbit classes)
        """
        # First term: sum of floor(t_i/2) for each cycle
        first_term = sum(t // 2 for t in partition)
        
        # Second term: sum of gcd(t_j, t_k) for all pairs
        second_term = 0
        for i in range(len(partition)):
            for j in range(i + 1, len(partition)):
                second_term += math.gcd(partition[i], partition[j])
        
        return first_term + second_term


class CompositionUtils:
    """
    Utility class for working with compositions.
    
    This class provides methods for:
    1. Generating weak and strong compositions
    2. Computing equivalence classes under cyclic shifts
    3. Working with the general V(k,n) formula
    """
    
    @staticmethod
    def weak_compositions(k: int, m: int) -> List[Tuple[int, ...]]:
        """
        Generate all weak compositions of k into m parts.
        
        Args:
            k: The integer to compose
            m: The number of parts
            
        Returns:
            List of weak compositions
        """
        if m == 0:
            return [()] if k == 0 else []
        if m == 1:
            return [(k,)]
        
        compositions = []
        for first_part in range(k + 1):
            for rest in CompositionUtils.weak_compositions(k - first_part, m - 1):
                compositions.append((first_part,) + rest)
        
        return compositions
    
    @staticmethod
    def strong_compositions(k: int, m: int) -> List[Tuple[int, ...]]:
        """
        Generate all strong compositions of k into m parts.
        
        Args:
            k: The integer to compose
            m: The number of parts
            
        Returns:
            List of strong compositions
        """
        weak = CompositionUtils.weak_compositions(k - m, m)
        return [tuple(x + 1 for x in comp) for comp in weak]
    
    @staticmethod
    def cyclic_shift(composition, shift: int):
        """
        Apply a cyclic shift to a composition.
        
        Args:
            composition: The composition to shift
            shift: The number of positions to shift
            
        Returns:
            The shifted composition
        """
        if not composition:
            return composition
        
        m = len(composition)
        shift = shift % m
        return composition[shift:] + composition[:shift]
    
    @staticmethod
    def equivalence_class_size(composition) -> int:
        """
        Compute the size of the equivalence class under cyclic shifts.
        
        Args:
            composition: The composition
            
        Returns:
            Size of the equivalence class
        """
        if not composition:
            return 1
        
        m = len(composition)
        for s in range(1, m + 1):
            if CompositionUtils.cyclic_shift(composition, s) == composition:
                return s
        
        return m
    
    @staticmethod
    def lcm(*args: int) -> int:
        """
        Compute the least common multiple of the arguments.
        
        Args:
            *args: Integers to compute LCM of
            
        Returns:
            LCM of the arguments
        """
        if not args:
            return 1
        
        result = args[0]
        for num in args[1:]:
            result = (result * num) // math.gcd(result, num)
        
        return result


class GraphModulePartitions:
    """
    Main class for partition computations in the Graph Module context.
    
    This class combines the functionality of PartitionUtils and CompositionUtils
    to provide a unified interface for V(k,n) computations.
    """
    
    def __init__(self, verbose: bool = True):
        """
        Initialize the GraphModulePartitions.
        
        Args:
            verbose: Whether to print progress information
        """
        self.verbose = verbose
    
    def _log(self, message: str):
        """Print log message if verbose mode is enabled."""
        if self.verbose:
            print(message)
    
    def compute_character_table_v2n(self, n: int) -> np.ndarray:
        """
        Compute the character table for V(2,n) using partition utilities.
        
        Args:
            n: The size parameter
            
        Returns:
            Character table as numpy array
        """
        self._log(f"Computing character table for V(2,{n}) using partition utilities")
        
        partitions = PartitionUtils.generate_partitions(n)
        character_table = np.zeros(len(partitions), dtype=object)
        
        for i, partition in enumerate(partitions):
            loops = PartitionUtils.compute_loops_v2n(n, partition)
            character_table[i] = 2 ** loops
        
        return character_table
    
    def compute_conjugacy_class_sizes(self, n: int) -> np.ndarray:
        """
        Compute conjugacy class sizes for all partitions of n.
        
        Args:
            n: The size parameter
            
        Returns:
            Array of conjugacy class sizes
        """
        partitions = PartitionUtils.generate_partitions(n)
        class_sizes = np.zeros(len(partitions), dtype=object)
        
        for i, partition in enumerate(partitions):
            class_sizes[i] = PartitionUtils.conjugacy_class_size(partition, n)
        
        return class_sizes
    
    def compute_trivial_multiplicity_v2n(self, n: int) -> int:
        """
        Compute the multiplicity of the trivial representation in V(2,n).
        
        Args:
            n: The size parameter
            
        Returns:
            Multiplicity of the trivial representation
        """
        self._log(f"Computing trivial multiplicity for V(2,{n})")
        
        character_table = self.compute_character_table_v2n(n)
        class_sizes = self.compute_conjugacy_class_sizes(n)
        
        # Use Burnside's lemma: (1/|G|) * sum of character values
        total = sum(character_table[i] * class_sizes[i] for i in range(len(character_table)))
        return int(total // math.factorial(n))
    
    def analyze_partition_structure(self, n: int) -> Dict:
        """
        Analyze the partition structure for a given n.
        
        Args:
            n: The size parameter
            
        Returns:
            Dictionary containing analysis results
        """
        partitions = PartitionUtils.generate_partitions(n)
        
        analysis = {
            'n': n,
            'num_partitions': len(partitions),
            'partitions': partitions,
            'character_table': self.compute_character_table_v2n(n),
            'conjugacy_class_sizes': self.compute_conjugacy_class_sizes(n),
            'trivial_multiplicity': self.compute_trivial_multiplicity_v2n(n)
        }
        
        return analysis


# Convenience functions for backward compatibility
def generate_partitions(n: int) -> List[List[int]]:
    """Generate all integer partitions of n."""
    return PartitionUtils.generate_partitions(n)


def conjugacy_class_size(partition: List[int], n: int) -> int:
    """Compute conjugacy class size for a partition."""
    return PartitionUtils.conjugacy_class_size(partition, n)


def compute_loops_v2n(n: int, partition: List[int]) -> int:
    """Compute loops for V(2,n) given a partition."""
    return PartitionUtils.compute_loops_v2n(n, partition)
