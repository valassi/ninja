// Copyright (C) 2026 CERN.
// Licensed under the GNU General Public License (version 3 or later), as Ninja.
// Created by A. Valassi (Dec 2026) for the vectorized Ninja project (vninja).
// Developed within project MadVfold (arXiv:2609.23500).
//
// Step 18e: a memory pool for the arrays that Ninja allocates in each call
// (the cuts of CutsVector, their PartitionInt arrays cp, the tensors of
// TensorNumerator), which genvsources.sed redirects here instead of
// new[]/delete[]. Freed blocks are kept in per-thread free lists by size
// class (powers of two) and reused, so that after the first calls of each
// class there is no malloc/free (and no memalign for the 32/64-byte aligned
// SIMD types). The memory is never returned to the system: the pool holds
// at most the peak memory of one Ninja call per size class and thread.
// The arrays are default-initialized as with new[] (the values computed by
// Ninja do not change).

#ifndef VNINJA_POOL_HH
#define VNINJA_POOL_HH

#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <new>

namespace vninja_pool
{
  // The header in front of each block: its size class and number of elements
  struct alignas( 64 ) Header
  {
    std::size_t bin;
    std::size_t n;
  };

  constexpr int nbins = 48;

  inline void*& freeList( int bin )
  {
    static thread_local void* heads[nbins] = {};
    return heads[bin];
  }

  // Allocate a block for n elements of nbytes in total (64-byte aligned)
  inline void* allocate( std::size_t nbytes, std::size_t n )
  {
    const std::size_t total = nbytes + sizeof( Header );
    int bin = 7; // 128 bytes at least
    while( ( std::size_t( 1 ) << bin ) < total ) bin++;
    if( bin >= nbins )
    {
      std::fprintf( stderr, "ERROR! vninja_pool: allocation of %zu bytes is too large\n", nbytes );
      std::abort();
    }
    void*& head = freeList( bin );
    char* blk;
    if( head )
    {
      blk = static_cast<char*>( head );
      head = *reinterpret_cast<void**>( blk );
    }
    else
    {
      blk = static_cast<char*>( std::aligned_alloc( 64, std::size_t( 1 ) << bin ) );
      if( !blk )
      {
        std::fprintf( stderr, "ERROR! vninja_pool: out of memory\n" );
        std::abort();
      }
    }
    Header* hdr = reinterpret_cast<Header*>( blk );
    hdr->bin = bin;
    hdr->n = n;
    return blk + sizeof( Header );
  }

  // Return a block to its free list, and get its number of elements
  inline std::size_t deallocate( void* p )
  {
    char* blk = static_cast<char*>( p ) - sizeof( Header );
    const Header* hdr = reinterpret_cast<const Header*>( blk );
    const int bin = hdr->bin;
    const std::size_t n = hdr->n;
    void*& head = freeList( bin );
    *reinterpret_cast<void**>( blk ) = head;
    head = blk;
    return n;
  }

  // Replacements of new T[n] and delete [] p
  template<typename T>
  T* newArray( std::size_t n )
  {
    static_assert( alignof( T ) <= 64, "vninja_pool: alignment above 64 bytes" );
    T* a = static_cast<T*>( allocate( n * sizeof( T ), n ) );
    for( std::size_t i = 0; i < n; i++ ) ::new( static_cast<void*>( a + i ) ) T;
    return a;
  }

  template<typename T>
  void deleteArray( T* a )
  {
    if( !a ) return;
    // the number of elements is read before the block is reused
    char* blk = reinterpret_cast<char*>( a ) - sizeof( Header );
    const std::size_t n = reinterpret_cast<const Header*>( blk )->n;
    for( std::size_t i = n; i > 0; i-- ) a[i - 1].~T();
    deallocate( a );
  }
}

#endif // VNINJA_POOL_HH
