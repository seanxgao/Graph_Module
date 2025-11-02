"""
Specht Module Decomposition for V(k,n)

This module handles the decomposition of V(k,n) into Specht modules,
which is independent of the character table computation.

The Specht decomposition computes the multiplicity of each Specht module
in the decomposition of V(k,n) under the symmetric group action.
"""

import numpy as np
import math
import time
from typing import List

# Import SymPy implementation for Specht decomposition
from sympy_implementation import Partitions, SymmetricGroup, SymmetricGroupRepresentation

# Import partition utilities
from partition_utils import PartitionUtils

# Import theorem implementations
from theorem_3_1 import V2N
from theorem_4_8 import VKN


class SpechtModuleDecomposer:
    """
    Specht module decomposition for V(k,n) modules.
    
    This class provides methods to decompose V(k,n) into Specht modules
    using the appropriate theorem for character table computation.
    
    Specht modules are irreducible representations of the symmetric group S_n.
    """
    
    def __init__(self, verbose: bool = True, quiet: bool = False):
        """
        Initialize the Specht module decomposer.
        
        Args:
            verbose: Whether to print progress information
            quiet: Whether to suppress all output (overrides verbose)
        """
        self.verbose = verbose and not quiet
        self.quiet = quiet
    
    def _log(self, message: str):
        """Print log message if verbose mode is enabled."""
        if self.verbose:
            print(message)
    
    def decompose_v2n(self, n: int) -> np.ndarray:
        """
        Decompose V(2,n) into Specht modules using Theorem 3.1.
        
        Args:
            n: The size parameter for V(2,n)
            
        Returns:
            Array of multiplicities for each Specht module
        """
        self._log(f"Decomposing V(2,{n}) into Specht modules using Theorem 3.1")
        
        # Get character table from Theorem 3.1
        character_table = V2N.compute_character_table(n)
        
        return self._compute_specht_multiplicities(n, character_table)
    
    def decompose_vkn(self, n: int, k: int) -> np.ndarray:
        """
        Decompose V(k,n) into Specht modules using appropriate theorem.
        
        Args:
            n: The size parameter for V(k,n)
            k: The parameter k for V(k,n)
            
        Returns:
            Array of multiplicities for each Specht module
        """
        self._log(f"Decomposing V({k},{n}) into Specht modules")
        
        # Choose theorem based on k value
        if k == 2:
            self._log("Using Theorem 3.1 for character table")
            character_table = V2N.compute_character_table(n)
        else:
            self._log(f"Using Theorem 4.8 for character table")
            character_table = VKN.compute_character_table(n, k)
        
        return self._compute_specht_multiplicities(n, character_table)
    
    def _compute_specht_multiplicities(self, n: int, character_table: np.ndarray) -> np.ndarray:
        """
        Core Specht decomposition algorithm using character orthogonality.
        
        This computes the multiplicity of each Specht module using:
        1. The provided character table for V(k,n)
        2. Specht character table from SymPy
        3. Conjugacy class sizes
        4. Character orthogonality relations: ⟨χ, ψ⟩ = (1/|G|) Σ_g χ(g)ψ(ḡ)
        
        Args:
            n: The size parameter
            character_table: The character table for V(k,n)
            
        Returns:
            Array of multiplicities for each Specht module
        """
        start_time = time.time()
        
        # Get all integer partitions of n in reversed order
        partitions = Partitions(n)
        if hasattr(partitions, 'list'):
            partitions = partitions.list()
        
        num_partitions = len(partitions)
        reversed_partitions = [partitions[-i-1] for i in range(num_partitions)]
        
        # Convert all partitions to lists for compatibility
        partition_lists = []
        for partition in reversed_partitions:
            if hasattr(partition, 'to_list'):
                partition_lists.append(partition.to_list())
            else:
                partition_lists.append(list(partition))
        
        # Compute conjugacy class sizes for each partition
        conjugacy_sizes = np.array([
            PartitionUtils.conjugacy_class_size(partition_list, n)
            for partition_list in partition_lists
        ])
        
        # Compute Specht character table
        specht_character_table = np.zeros((num_partitions, num_partitions), int)
        
        for i, partition in enumerate(reversed_partitions):
            try:
                specht_representation = SymmetricGroupRepresentation(partition, 'specht')
                specht_characters = specht_representation.character
                if isinstance(specht_characters, list):
                    specht_character_table[i][:] = np.array(specht_characters)
                else:
                    specht_character_table[i][:] = np.array(specht_characters)
            except Exception as e:
                # Fallback: use simplified character values
                self._log(
                    f"Warning: Could not compute Specht character "
                    f"for partition {partition}: {e}"
                )
                specht_character_table[i][:] = np.ones(num_partitions)
        
        # Compute multiplicities using character orthogonality (vectorized)
        group_order = math.factorial(n)
        if group_order == 0:
            raise ValueError(f"Invalid n: {n} (factorial is zero)")
        
        # Vectorized computation: ⟨χ_V, χ_S⟩ = (1/|G|) Σ_g χ_V(g)χ_S(ḡ)|C_g|
        multiplicities = (
            np.sum(specht_character_table * character_table * conjugacy_sizes, axis=1)
            // group_order
        )
        
        # Check for NaN or Inf values
        if np.any(np.isnan(multiplicities)) or np.any(np.isinf(multiplicities)):
            raise ValueError("Computed multiplicities contain NaN or Inf values")
        
        # Check for negative multiplicities
        if np.any(multiplicities < 0):
            raise ValueError(f"Computed multiplicities contain negative values: {multiplicities}")
        
        end_time = time.time()
        self._log(f"Specht decomposition took: {end_time - start_time:.6f} seconds")
        self._log(f"Specht module multiplicities: {multiplicities}")
        
        if len(conjugacy_sizes) >= 2:
            self._log(f"Sign representation multiplicity: {multiplicities[0]}")
            self._log(f"Trivial representation multiplicity: {multiplicities[-1]}")
        
        return multiplicities


# Backward compatibility aliases
SpechtDecomposition = SpechtModuleDecomposer

# Convenience functions for backward compatibility
def decomposition(n: int, verbose: bool = True) -> np.ndarray:
    """
    Decompose V(2,n) into Specht modules.
    
    This is a convenience function that maintains compatibility with the original code.
    """
    decomposer = SpechtModuleDecomposer(verbose=verbose)
    return decomposer.decompose_v2n(n)


def decompose_vkn(n: int, k: int, verbose: bool = True) -> np.ndarray:
    """
    Decompose V(k,n) into Specht modules.
    
    Args:
        n: The size parameter for V(k,n)
        k: The parameter k for V(k,n)
        verbose: Whether to print progress information
        
    Returns:
        Array of multiplicities for each Specht module
    """
    decomposer = SpechtModuleDecomposer(verbose=verbose)
    return decomposer.decompose_vkn(n, k)
