/*--------------------------------------------------------------------------*/
/*------------------------- File SatelliteSolver.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the SatelliteSolver class, a Solver that solves the
 * Lagrangian subproblem of a SatelliteBlock by enumeration of its orbits.
 *
 * \author Luca Mencarelli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Luca Mencarelli
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ DEFINITIONS -------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __SatelliteSolver
 #define __SatelliteSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include "Solver.h"

#include <algorithm>
#include <vector>

#include "SatelliteBlock.h"

/*--------------------------------------------------------------------------*/
/*--------------------------- NAMESPACE & USING ----------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
/*--------------------------------------------------------------------------*/
/*-------------------------------- CLASSES ---------------------------------*/
/*--------------------------------------------------------------------------*/
/** @defgroup SatelliteSolver_CLASSES Classes in SatelliteSolver.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS SatelliteSolver --------------------------*/
/*--------------------------------------------------------------------------*/
/*----------------------------- GENERAL NOTES ------------------------------*/
/*--------------------------------------------------------------------------*/
/// Solver for SatelliteBlock
/** SatelliteSolver is a Solver that exploits the structure of a single
 * SatelliteBlock to solve it "by inspection", without any general-purpose
 * MILP solver. It is the Solver attached to each SatelliteBlock when the
 * ConstellationBlock is solved by Lagrangian decomposition (e.g., by
 * LagrangianDualSolver and BundleSolver): the constraints of
 * ConstellationBlock, the only ones linking different SatelliteBlock, are
 * dualized, so that the Lagrangian function decomposes into one subproblem
 * per SatelliteBlock, whose Objective is a LinearFunction with coefficient
 * lambdaz for zeta, lambda3 for thetaVar and lambda11[ m ][ t ] for every
 * xi[ m ][ t ] (any of them may be missing, i.e., zero).
 *
 * The subproblem is solved exactly. An inactive satellite has all the
 * Variable zero and cost 0. An active one has an orbit c and a threshold
 * \f$ \theta \in [ \theta^{\max} / 20 , \theta^{\max} ] \f$ (see
 * SatelliteBlock::get_theta()); with d[ m ][ t ] = max( Delta_lat ,
 * Delta_long ) of orbit c, xi[ m ][ t ] can be 1 iff d[ m ][ t ] <= \f$
 * \theta \f$, and at least one of them has to be. Hence, for fixed c and
 * \f$ \theta \f$ the best xi[][] are those with negative lambda11[ m ][ t ]
 * among the allowed ones, or the allowed one with the smallest
 * lambda11[ m ][ t ] if none is negative. Since the cost lambda3 \f$ \theta
 * \f$ is linear and the set of the allowed xi[][] only changes at the
 * values d[ m ][ t ], an optimal \f$ \theta \f$ is among \f$
 * \theta^{\max} / 20 \f$, \f$ \theta^{\max} \f$ and the d[ m ][ t ] in
 * between: for each orbit, these are scanned in increasing order, which
 * takes O( n t log( n t ) ) time. The value of the solution is the
 * constant term of the Objective plus min( lambdaz + the best cost of an
 * active satellite , 0 ), and it is both a lower and an upper bound.
 * Since compute() always reads the whole Objective, the Modification
 * received by the Solver are simply discarded. */

class SatelliteSolver : public Solver {

/*--------------------------------------------------------------------------*/
/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*------------------------------ PUBLIC TYPES ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public types
 *  @{ */

 using Index = Block::Index; ///< the type of the indices

/** @} ---------------------------------------------------------------------*/
/*-------------- CONSTRUCTING AND DESTRUCTING SatelliteSolver --------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructing and destructing SatelliteSolver
 *  @{ */

 /// constructor: initializes the (empty) solution

 SatelliteSolver( void )
  : Solver() , objective_opt( 0 ) , orbit_opt( -1 ) , theta_opt( 0 ) ,
    lambda3( 0 ) ,
    lambdaz( 0 ) ,
    f_has_sol( false ) {}

/*--------------------------------------------------------------------------*/
 /// destructor: there is nothing to release

 virtual ~SatelliteSolver() {}

/** @} ---------------------------------------------------------------------*/
/*------------------------- OTHER INITIALIZATIONS --------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Other initializations
 *  @{ */

 /// set the (pointer to the) Block that the Solver has to solve
 /** Sets the Block that the Solver has to solve, which must be a
  * SatelliteBlock (exception is thrown otherwise); any solution found for
  * the previous Block is discarded. */

 void set_Block( Block * block ) override {
  if( block == f_Block ) // actually doing nothing
   return;               // cowardly and silently return

  if( block && ( ! dynamic_cast< SatelliteBlock * >( block ) ) )
   throw( std::invalid_argument(
    "SatelliteSolver::set_Block: block must be a SatelliteBlock" ) );

  Solver::set_Block( block ); // attach to the new Block
  f_has_sol = false;
  }

/** @} ---------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE Block ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Solving the SatelliteBlock
 *  @{ */

 /// solve the SatelliteBlock
 /** Solves the SatelliteBlock by enumeration of its candidate orbits [see
  * the class comments]. Returns kOK on success, kBlockLocked if the Block
  * cannot be read_lock()-ed, and kError if there is no Block or if its
  * Objective is not a FRealObjective with a LinearFunction of the Variable
  * zeta, thetaVar and xi[][]. */

 int compute( bool changedvars = true ) override {
  lock(); // first of all, acquire self-lock

  if( ! f_Block ) { // there is no SatelliteBlock to solve
   unlock();
   return( kError );
   }

  bool owned = f_Block->is_owned_by( f_id );      // check if already locked
  if( ( ! owned ) && ( ! f_Block->read_lock() ) ) { // if not try to lock
   unlock();
   return( kBlockLocked ); // return error on failure
   }

  process_outstanding_Modification();
  f_has_sol = false;

  int status = kError;
  auto SATB = dynamic_cast< SatelliteBlock * >( f_Block );
  auto obj = SATB ? dynamic_cast< FRealObjective * >( SATB->get_objective() )
                  : nullptr;
  auto lf = obj ? dynamic_cast< LinearFunction * >( obj->get_function() )
                : nullptr;

  if( lf && read_multipliers( SATB , lf ) ) {
   const auto t = SATB->get_t();
   const auto n = SATB->get_n();
   const auto thmax = SATB->get_theta();
   const auto thmin = thmax / 20;

   // for each orbit, the pairs ( d , ( j , tt ) ) by increasing d, where d
   // is the larger distance of target j at time stamp tt from the orbit;
   // the candidate thresholds are scanned in increasing order, the allowed
   // xi[][] growing with them
   std::vector< std::pair< double , Index > > dist( n * t );
   double best = Inf< double >();  // the best cost of an active satellite
   orbit_opt = -1;
   theta_opt = 0;

   for( Index i = 0 ; i < SATB->get_numOrbit() ; ++i ) {
    for( Index j = 0 ; j < n ; ++j )
     for( Index tt = 0 ; tt < t ; ++tt )
      dist[ j * t + tt ] = std::make_pair(
		       std::max( SATB->get_Delta_lat( i , j , tt ) ,
				 SATB->get_Delta_long( i , j , tt ) ) ,
		       j * t + tt );
    std::sort( dist.begin() , dist.end() );

    std::vector< double > cand( 1 , thmin );
    for( const auto & dk : dist )
     if( ( dk.first > thmin ) && ( dk.first < thmax ) )
      cand.push_back( dk.first );
    cand.push_back( thmax );

    double negsum = 0;                 // the sum of the negative costs
    double minc = Inf< double >();     // the smallest cost
    Index k = 0;
    for( auto th : cand ) {
     for( ; ( k < dist.size() ) && ( dist[ k ].first <= th ) ; ++k ) {
      const auto c = lambda11.data()[ dist[ k ].second ];
      if( c < 0 )
       negsum += c;
      minc = std::min( minc , c );
      }
     if( ! k )  // no target can be observed
      continue;
     const auto cost = lambda3 * th + ( minc < 0 ? negsum : minc );
     if( cost < best ) {
      best = cost;
      orbit_opt = i;
      theta_opt = th;
      }
     }
    }

   // "doing nothing" (cost 0) is always possible
   objective_opt = 0;
   if( ( orbit_opt > -1 ) && ( lambdaz + best < 0 ) )
    objective_opt = lambdaz + best;
   else
    orbit_opt = -1;

   // the xi[][] of the chosen orbit and threshold
   xi_new.resize( boost::extents[ n ][ t ] );
   std::fill_n( xi_new.data() , xi_new.num_elements() , 0.0 );
   if( orbit_opt > -1 ) {
    Index argmin = n * t;
    bool anyneg = false;
    for( Index j = 0 ; j < n ; ++j )
     for( Index tt = 0 ; tt < t ; ++tt ) {
      if( std::max( SATB->get_Delta_lat( orbit_opt , j , tt ) ,
		    SATB->get_Delta_long( orbit_opt , j , tt ) ) > theta_opt )
       continue;
      const auto c = lambda11[ j ][ tt ];
      if( c < 0 ) {
       xi_new[ j ][ tt ] = 1;
       anyneg = true;
       }
      if( ( argmin == n * t ) || ( c < lambda11.data()[ argmin ] ) )
       argmin = j * t + tt;
      }
    if( ! anyneg )
     xi_new.data()[ argmin ] = 1;
    }

   objective_opt += lf->get_constant_term();

   f_has_sol = true;
   status = kOK;
   }

  if( ! owned )             // if the Block was actually read_locked
   f_Block->read_unlock(); // read_unlock it

  unlock(); // unlock the mutex

  return( status );
  }

/** @} ---------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Accessing the found solutions (if any)
 *  @{ */

 /// returns the value found by the last call to compute()
 /** Returns the value found by the last call to compute() [see the class
  * comments], the optimum of the SatelliteBlock, which is used as both
  * lower and upper bound; before any successful compute() this is -Inf. */

 OFValue get_lb( void ) override {
  return( f_has_sol ? objective_opt : -Inf< OFValue >() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the value found by the last call to compute()
 /** Same as get_lb(), but returning +Inf before any successful compute(). */

 OFValue get_ub( void ) override {
  return( f_has_sol ? objective_opt : Inf< OFValue >() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the value of the solution found by the last call to compute()

 OFValue get_var_value( void ) override { return( get_ub() ); }

/*--------------------------------------------------------------------------*/
 /// returns true if the last call to compute() has found a solution

 bool has_var_solution( void ) override { return( f_has_sol ); }

/*--------------------------------------------------------------------------*/
 /// writes the solution found by compute() in the SatelliteBlock
 /** Writes the solution found by the last call to compute() in the
  * Variable of the SatelliteBlock: if an orbit has been chosen, zeta is 1,
  * the activation of that orbit is 1 (all the others 0), the threshold and
  * the xi[][] are those found by compute(); otherwise,
  * all the Variable are 0. Nothing is done if there is no solution, or if
  * solc is a SimpleConfiguration< int > with value 2. */

 void get_var_solution( Configuration * solc = nullptr ) override {
  if( ( ! f_Block ) || ( ! f_has_sol ) ) // no solution to write
   return;                             // cowardly and silently return

  auto tsolc = dynamic_cast< SimpleConfiguration< int > * >( solc );
  if( tsolc && ( tsolc->f_value == 2 ) )
   return;

  auto SATB = static_cast< SatelliteBlock * >( f_Block );
  const bool active = orbit_opt > -1;

  SATB->set_zeta1( active ? 1 : 0 );
  SATB->set_thetaVar1( active ? theta_opt : 0 );

  for( Index i = 0 ; i < SATB->get_numOrbit() ; ++i )
   SATB->set_activation1( i , 0 );
  if( active )
   SATB->set_activation1( orbit_opt , 1 );

  for( Index j = 0 ; j < SATB->get_n() ; ++j )
   for( Index k = 0 ; k < SATB->get_t() ; ++k )
    SATB->set_xi1( j , k , active ? xi_new[ j ][ k ] : 0.0 );
  }

/** @} ---------------------------------------------------------------------*/
/*------------- METHODS FOR ADDING / REMOVING / CHANGING DATA --------------*/
/*--------------------------------------------------------------------------*/
/** @name Changing the data of the model
 *  @{ */

 /// discards all the outstanding Modification
 /** Since compute() reads the whole Objective every time, the
  * Modification need not be processed: they are just discarded. */

 void process_outstanding_Modification( void ) {
  // the lock is given back however the scope is left
  while( f_mod_lock.test_and_set( std::memory_order_acquire ) )
   ;
  struct ModUnlock {
   std::atomic_flag & f;
   ~ModUnlock() { f.clear( std::memory_order_release ); }
   } mod_unlock{ f_mod_lock };

  v_mod.clear(); // all Modification tackled, clear the list
  }

/** @} ---------------------------------------------------------------------*/
/*---------------------- PROTECTED PART OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED METHODS ----------------------------*/
/*--------------------------------------------------------------------------*/

 /// reads lambdaz, lambda3 and lambda11[][] out of the Objective
 /** Reads the coefficients of zeta (lambdaz), of thetaVar (lambda3) and of
  * the xi[][] (lambda11[][]) out of the LinearFunction lf of the Objective
  * of SATB, those of the missing Variable being 0. Returns false if lf has
  * some other Variable. */

 bool read_multipliers( SatelliteBlock * SATB , LinearFunction * lf ) {
  const auto t = SATB->get_t();
  const auto n = SATB->get_n();

  lambdaz = lambda3 = 0;
  lambda11.resize( boost::extents[ n ][ t ] );
  std::fill_n( lambda11.data() , lambda11.num_elements() , 0.0 );

  const ColVariable * xi0 = ( n && t ) ? SATB->i2p_r( 0 , 0 ) : nullptr;
  for( const auto & [ var , coeff ] : lf->get_v_var() ) {
   if( var == SATB->i2p_z() )
    lambdaz = coeff;
   else if( var == SATB->i2p_theta() )
    lambda3 = coeff;
   else {
    const auto pos = xi0 ? var - xi0 : -1;
    if( ( pos < 0 ) || ( Index( pos ) >= n * t ) )
     return( false );
    lambda11[ pos / t ][ pos % t ] = coeff;
    }
   }

  return( true );
  }

/*--------------------------------------------------------------------------*/
/*---------------------------- PROTECTED FIELDS ----------------------------*/
/*--------------------------------------------------------------------------*/

 double objective_opt; ///< the value found by compute()
 int orbit_opt;        ///< the chosen orbit, -1 if the satellite is inactive
 double theta_opt;     ///< the chosen threshold

 boost::multi_array< double , 2 > xi_new;   ///< the xi[][] of the solution
 boost::multi_array< double , 2 > lambda11; ///< the costs of the xi[][]
 double lambda3;                           ///< the cost of thetaVar
 double lambdaz;                           ///< the cost of zeta

 bool f_has_sol; ///< true if compute() has found a solution

/*--------------------------------------------------------------------------*/
/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*----------------------------- PRIVATE FIELDS -----------------------------*/
/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 }; // end( class( SatelliteSolver ) )

/** @} end( group( SatelliteSolver_CLASSES ) ) */
/*--------------------------------------------------------------------------*/

} // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif /* SatelliteSolver.h included */

/*--------------------------------------------------------------------------*/
/*----------------------- End File SatelliteSolver.h -----------------------*/
/*--------------------------------------------------------------------------*/
