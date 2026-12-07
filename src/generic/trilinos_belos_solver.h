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

#ifndef OOMPH_TRILINOS_BELOS_SOLVER_HEADER
#define OOMPH_TRILINOS_BELOS_SOLVER_HEADER

#include "iterative_linear_solver.h"

namespace oomph
{
  //===========================================================================
  // hierher tmp comment: serial, unpreconditioned and GMRES will soon disappear
  /// Serial, unpreconditioned GMRES solver using the Trilinos Tpetra and
  /// Belos packages.
  //===========================================================================
  class TrilinosBelosSolver : public IterativeLinearSolver
  {
  public:

   
    /// The solver types currently supported by this class.
    enum Belos_solver_types
    {
     GMRES // hierher add bicgstab, cg and whatever else we can have
    };

    /// Constructor
    TrilinosBelosSolver();

    /// Destructor
    ~TrilinosBelosSolver() override;

    /// Broken copy constructor
    TrilinosBelosSolver(const TrilinosBelosSolver&) = delete;

    /// Broken assignment operator
    void operator=(const TrilinosBelosSolver&) = delete;

    /// Solve the linear system assembled from the problem.
    void solve(Problem* const& problem_pt, DoubleVector& result) override;

    /// Solve the linear system specified by a CRDoubleMatrix and RHS.
    void solve(DoubleMatrixBase* const& matrix_pt,
               const DoubleVector& rhs,
               DoubleVector& result) override;

    /// Resolve is deliberately unsupported because this implementation does
    /// not retain a matrix between solves.
    // hierher currently broken: fix or leave. There's no LU decomposition
    // etc to recycle here anyway, so I'm not sure what we'd gain.
    void resolve(const DoubleVector& rhs, DoubleVector& result) override;
   
    /// Number of iterations taken by the most recent solve attempt.
    unsigned iterations() const override
    {
      return Iterations;
    }

    /// Relative residual ||A x - b|| / ||b|| from the most recent solve.
    double achieved_residual() const
    {
      return Achieved_residual;
    }

    /// Whether the most recent solve converged according to Belos.
    bool converged() const
    {
      return Converged;
    }

    /// Access function to the selected Belos solver type (classified by enum).
    unsigned& solver_type()
    {
      return Solver_type;
    }

  private:
   
    /// Ensure that the Tpetra/Kokkos runtime is initialized.
    /// If not, oomph-lib can will do it and be in charge of
    /// initalisation and destruction
    // hierher possibly move into a helper namespace; make the solver (and
   // any other tpetra sharing/using classes member of a base class,
   // TpetraSharingObject, say, that has the Shares_oomph_tpetra_use boolean.
   // would pass a pointer to that object to the helper function which
   // keeps track of active "sharers"
    void setup_tpetra();

    /// Stores the selected solver type (according to enum)
    unsigned Solver_type;

    /// Stores the number of iterations used by the last solve attempt.
    unsigned Iterations;

    /// Stores the explicitly computed relative residual.
    double Achieved_residual;

    /// Indicates whether the last solve converged.
    bool Converged;

    /// Boolean to indicates that this solver participates in
    /// Tpetra usage managed by oomph-lib
    bool Shares_oomph_tpetra_use;
   
  };
} // namespace oomph

#endif
