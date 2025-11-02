"""
Theorem 3.1 Implementation for V(2,n) Modules

This module implements Theorem 3.1 from the paper, which provides a simple
and efficient formula for computing $|\\text{Class}(\\pi)|$ specifically for V(2,n) modules.

Theorem 3.1: For V(2,n), $|\\text{Class}(\\pi)| = \\sum_i \\lfloor t_i/2 \\rfloor + \\sum_{i<j} \\gcd(t_i, t_j)$

This is the specialized, optimized implementation for the k=2 case.
"""

import numpy as np
import math
from typing import List
from sympy_implementation import Partitions


class V2N:
    """
    Class count calculator for V(2,n) modules using Theorem 3.1.
    
    This class computes the number of orbit classes |Class(π)| for V(2,n) modules
    using the optimized formula from Theorem 3.1.
    """
    
    @staticmethod
    def compute_orbit_classes(cycle_type: List[int]) -> int:
        """
        Compute the number of orbit classes using Theorem 3.1 formula for V(2,n).
        
        This implements: $|\\text{Class}(\\pi)| = \\sum_i \\lfloor t_i/2 \\rfloor + \\sum_{i<j} \\gcd(t_i, t_j)$
        
        Args:
            cycle_type: The cycle type representing the permutation type
            
        Returns:
            Number of orbit classes according to Theorem 3.1
        """
        # First term: sum of floor(t_i/2) for each cycle length
        floor_sum = sum(cycle_length // 2 for cycle_length in cycle_type)
        
        # Second term: sum of gcd(t_i, t_j) for all pairs i < j
        gcd_sum = 0
        for i in range(len(cycle_type)):
            for j in range(i + 1, len(cycle_type)):
                gcd_sum += math.gcd(cycle_type[i], cycle_type[j])
        
        return floor_sum + gcd_sum
    
    @staticmethod
    def compute_character_table(n: int) -> np.ndarray:
        """
        Compute character table for V(2,n) using Theorem 3.1.
        
        Args:
            n: The size parameter for V(2,n)
            
        Returns:
            Character table as numpy array
        """
        if n < 1:
            raise ValueError(f"n must be >= 1, got {n}")
        
        # Get all integer partitions of n in reversed order
        partitions = Partitions(n)
        if hasattr(partitions, 'list'):
            partitions = partitions.list()
        reversed_partitions = list(reversed(partitions))
        
        # Compute orbit class counts for each partition using Theorem 3.1
        orbit_counts = np.array([
            V2N.compute_orbit_classes(cycle_type)
            for cycle_type in reversed_partitions
        ])
        
        # Compute character table: χ(π) = 2^|Class(π)|
        character_table = np.power(2, orbit_counts, dtype=np.object_)
        
        return character_table
    
    @staticmethod
    def compute_trivial_multiplicity(n: int) -> int:
        """
        Compute trivial representation multiplicity for V(2,n) using Theorem 3.1.
        
        Args:
            n: The size parameter for V(2,n)
            
        Returns:
            Multiplicity of the trivial representation
        """
        # Get character table
        character_table = V2N.compute_character_table(n)
        
        # Get all integer partitions of n in reversed order
        partitions = Partitions(n)
        if hasattr(partitions, 'list'):
            partitions = partitions.list()
        reversed_partitions = list(reversed(partitions))
        
        # Compute conjugacy class sizes for each partition
        conjugacy_sizes = np.array([
            V2N._compute_conjugacy_class_size(cycle_type, n)
            for cycle_type in reversed_partitions
        ])
        
        # Compute trivial multiplicity using Burnside's lemma
        group_order = math.factorial(n)
        if group_order == 0:
            raise ValueError(f"Invalid n: {n} (factorial is zero)")
        trivial_multiplicity = int(sum(character_table * conjugacy_sizes) // group_order)
        
        # Check for numerical issues
        if trivial_multiplicity < 0:
            raise ValueError(f"Invalid trivial multiplicity: {trivial_multiplicity}")
        
        return trivial_multiplicity
    
    @staticmethod
    def _compute_conjugacy_class_size(cycle_type: List[int], n: int) -> int:
        """
        Calculate the size of the conjugacy class for a given cycle type.
        
        Args:
            cycle_type: The cycle type representing the permutation
            n: The size parameter
            
        Returns:
            Size of the conjugacy class
        """
        group_order = math.factorial(n)
        
        # Count multiplicities of each cycle length
        cycle_multiplicities = {}
        for cycle_length in cycle_type:
            cycle_multiplicities[cycle_length] = cycle_multiplicities.get(cycle_length, 0) + 1
        
        # Compute denominator: product of (cycle_length^multiplicity * multiplicity!)
        denominator = 1
        for cycle_length, multiplicity in cycle_multiplicities.items():
            denominator *= (cycle_length ** multiplicity) * math.factorial(multiplicity)
        
        return group_order // denominator


# Backward compatibility aliases
ClassCountCalculator = V2N
V2NTheorem = V2N
Theorem3_1 = V2N

# Convenience functions for backward compatibility
def compute_v2n_character_table(n: int) -> np.ndarray:
    """
    Convenience function to compute character table for V(2,n) using Theorem 3.1.
    
    Args:
        n: The size parameter
        
    Returns:
        Character table as numpy array
    """
    return V2N.compute_character_table(n)


def compute_v2n_trivial_multiplicity(n: int) -> int:
    """
    Convenience function to compute trivial multiplicity for V(2,n) using Theorem 3.1.
    
    Args:
        n: The size parameter
        
    Returns:
        Multiplicity of the trivial representation
    """
    return V2N.compute_trivial_multiplicity(n)
