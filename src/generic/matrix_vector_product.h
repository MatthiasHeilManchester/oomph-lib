// LIC// ====================================================================
// LIC// This file forms part of oomph-lib, the object-oriented,
// LIC// multi-physics finite-element library, available
// LIC// at http://www.oomph-lib.org.
// LIC//
// LIC// Copyright (C) 2006-2026 Matthias Heil and Andrew Hazel
// LIC//
// LIC// This library is free software; you can redistribute it and/or
// LIC// modify it under the terms of the GNU Lesser General Public
// LIC// License as published by the Free Software Foundation; either
// LIC// version 2.1 of the License, or (at your option) any later version.
// LIC//
// LIC// This library is distributed in the hope that it will be useful,
// LIC// but WITHOUT ANY WARRANTY; without even the implied warranty of
// LIC// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
// LIC// Lesser General Public License for more details.
// LIC//
// LIC// You should have received a copy of the GNU Lesser General Public
// LIC// License along with this library; if not, write to the Free Software
// LIC// Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA
// LIC// 02110-1301  USA.
// LIC//
// LIC// The authors may be contacted at oomph-lib@maths.man.ac.uk.
// LIC//
// LIC//====================================================================
// Include guards
#ifndef OOMPH_MATRIX_VECTOR_PRODUCT_HEADER
#define OOMPH_MATRIX_VECTOR_PRODUCT_HEADER

// Config header
#ifdef HAVE_CONFIG_H
#include <oomph-lib-config.h>
#endif

#include "matrices.h"
#include "linear_algebra_distribution.h"
#ifdef OOMPH_HAS_OLD_TRILINOS
#include "trilinos_helpers.h"
#elif defined(OOMPH_HAS_NEW_TRILINOS)
#include "trilinos_tpetra_helper.h"
#endif

namespace oomph
{
  //=============================================================================
  /// Matrix vector product helper class.
  ///
  /// When Trilinos 16 is enabled, this class wraps an Epetra matrix. When
  /// Trilinos 17 is enabled, it owns a fill-complete Tpetra matrix. In either
  /// Trilinos case the matrix representation is constructed once by setup()
  /// and reused by subsequent products. The source CRDoubleMatrix must
  /// therefore remain unchanged after setup(); if it changes, setup() must be
  /// called again.
  ///
  /// If Trilinos is not available, or if an MPI matrix is locally replicated,
  /// the class retains its existing oomph-lib CRDoubleMatrix fallback.
  //=============================================================================
  class MatrixVectorProduct : public DistributableLinearAlgebraObject
  {
  public:
    /// Constructor
    MatrixVectorProduct()
    {
      // null pointers
#ifdef OOMPH_HAS_OLD_TRILINOS
      Epetra_matrix_pt = 0;
#elif defined(OOMPH_HAS_NEW_TRILINOS)
      Tpetra_matrix_pt = Teuchos::null;
#endif
      Oomph_matrix_pt = 0;
      Column_distribution_pt = 0;
      Using_trilinos = false;
      Ncol = 0;
    }

    /// Broken copy constructor
    MatrixVectorProduct(const MatrixVectorProduct&) = delete;

    /// Broken assignment operator
    void operator=(const MatrixVectorProduct&) = delete;

    /// Destructor
    ~MatrixVectorProduct()
    {
      this->clean_up_memory();
    }

    /// clear the memory
    void clean_up_memory()
    {
#ifdef OOMPH_HAS_OLD_TRILINOS
      delete Epetra_matrix_pt;
      Epetra_matrix_pt = 0;
#elif defined(OOMPH_HAS_NEW_TRILINOS)
      Tpetra_matrix_pt = Teuchos::null;
#endif
      delete Oomph_matrix_pt;
      Oomph_matrix_pt = 0;
      delete Column_distribution_pt;
      Column_distribution_pt = 0;
    }

    /// Setup the matrix vector product operator. The Trilinos 17
    /// implementation converts the CRDoubleMatrix to Tpetra storage here,
    /// including its row and domain maps, and reuses that representation for
    /// all subsequent products. The source matrix must not be changed after
    /// setup(); call setup() again after any such change.
    ///
    /// If Trilinos is not installed then this class still functions as
    /// expected, but there will be no computational speed gain.
    /// The optional argument col_dist_pt is the distribution of:
    /// x if using multiply(...) or y if using multiply_transpose(...)
    /// where this is A x = y. By default, this is assumed to the uniformly
    /// distributed based on matrix_pt->ncol().
    void setup(CRDoubleMatrix* matrix_pt,
               const LinearAlgebraDistribution* col_dist_pt = 0);

    /// Apply the operator to the vector x and return the result in
    /// the vector y
    void multiply(const DoubleVector& x, DoubleVector& y) const;

    /// Apply the transpose of the operator to the vector x and return
    /// the result in the vector y
    void multiply_transpose(const DoubleVector& x, DoubleVector& y) const;

    /// Access function to the number of columns.
    const unsigned& ncol() const
    {
      return Ncol;
    }

  private:
#ifdef OOMPH_HAS_OLD_TRILINOS
    /// Helper function for multiply(...)
    void trilinos_multiply_helper(const DoubleVector& x, DoubleVector& y) const;

    /// Helper function for multiply_transpose(...)
    void trilinos_multiply_transpose_helper(const DoubleVector& x,
                                            DoubleVector& y) const;

    /// The Epetra version of the matrix
    Epetra_CrsMatrix* Epetra_matrix_pt;
#elif defined(OOMPH_HAS_NEW_TRILINOS)
    /// Helper function for multiply(...)
    void tpetra_multiply_helper(const DoubleVector& x, DoubleVector& y) const;

    /// Helper function for multiply_transpose(...)
    void tpetra_multiply_transpose_helper(const DoubleVector& x,
                                          DoubleVector& y) const;

    /// The cached Tpetra version of the matrix
    Teuchos::RCP<TpetraHelper::TpetraMatrix> Tpetra_matrix_pt;
#endif

    /// boolean indicating whether we are using trilinos to perform
    /// matvec
    bool Using_trilinos;

    /// an oomph-lib matrix
    CRDoubleMatrix* Oomph_matrix_pt;

    /// The distribution of: x if using multiply(...) or y
    /// if using multiply_transpose(...) where this is A x = y.
    LinearAlgebraDistribution* Column_distribution_pt;

    /// number of columns of the matrix
    unsigned Ncol;
  };
} // namespace oomph
#endif
