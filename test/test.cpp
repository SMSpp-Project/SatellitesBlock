/*--------------------------------------------------------------------------*/
/*-------------------------- File test.cpp ---------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Unit test of SatellitesBlock, using nothing but the core SMS++ library.
 *
 * Each of the Block that are the root of a model of the module, i.e.,
 * ConstellationBlock, DiscreteConstellationBlock and MultiTargetBlock, is
 * constructed by the Block factory and loaded with the instance of the
 * module it is meant for [see data/txt], and then:
 *
 * - its abstract representation, and that of all its sub-Block, is
 *   generated with a FakeSolver registered to it, which has to receive no
 *   Modification at all: the abstract representation is part of the
 *   construction of the Block, and a Modification issued while generating
 *   it reaches whoever listens, e.g., the LagBFunction of a Lagrangian
 *   decomposition, which does not know the Block yet and throws;
 *
 * - the instance is loaded again into the same Block, and the abstract
 *   representation generated again has to have the same number of static
 *   Variable and Constraint, in the Block and in each sub-Block.
 *
 * Then, a SatelliteBlock built in memory with 3 orbits, 2 targets and 2
 * time stamps is solved by the SatelliteSolver for a fixed and for random
 * costs of zeta, of the threshold and of the xi[][], as in a Lagrangian
 * subproblem: the value has to be the optimum found by enumerating every
 * orbit and every nonempty set of observations, the cheapest threshold
 * being the smallest one that allows them if its cost is nonnegative and
 * the largest one otherwise, and the solution written in the Block has to
 * be feasible and have that value.
 *
 * The solution of the models, by a :MILPSolver and by the Lagrangian
 * decomposition with the Solver of this module on the sub-Block, is
 * cross-checked in the SatellitesBlock suite of the tests of the umbrella.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <iostream>
#include <string>
#include <vector>

#include "Block.h"
#include "FakeSolver.h"
#include "FRealObjective.h"
#include "LinearFunction.h"
#include "SatelliteSolver.h"

#include <cmath>
#include <random>

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/
/// generates the abstract representation of block and of all its sub-Block

static void generate_all( Block * block )
{
 block->generate_abstract_variables();
 for( auto sb : block->get_nested_Blocks() )
  generate_all( sb );
 block->generate_abstract_constraints();
 block->generate_objective();
 }

/*--------------------------------------------------------------------------*/
/// the number of static Variable and Constraint of block and its sub-Block

static std::vector< Block::Index > shape( Block * block )
{
 std::vector< Block::Index > s = { block->get_number_static_variables() ,
                                   block->get_number_static_constraints() };
 for( auto sb : block->get_nested_Blocks() ) {
  auto ss = shape( sb );
  s.insert( s.end() , ss.begin() , ss.end() );
  }
 return( s );
 }

/*--------------------------------------------------------------------------*/
/// the checks on the Block named classname, loaded with instance

static bool check( const std::string & classname ,
                   const std::string & instance )
{
 auto block = Block::new_Block( classname );
 if( ! block ) {
  std::cout << classname << ": not present in the Block factory"
            << std::endl;
  return( false );
  }

 bool ok = true;
 try {
  block->load( instance );
  if( block->get_nested_Blocks().empty() ) {
   std::cout << classname << ": no sub-Block after load()" << std::endl;
   ok = false;
   }

  auto fake = new FakeSolver();
  block->register_Solver( fake );
  generate_all( block );
  if( ! fake->get_Modification_list().empty() ) {
   std::cout << classname << ": " << fake->get_Modification_list().size()
             << " Modification issued while generating the abstract "
             << "representation" << std::endl;
   ok = false;
   }
  block->unregister_Solvers( true );

  const auto first = shape( block );
  block->load( instance );
  generate_all( block );
  if( shape( block ) != first ) {
   std::cout << classname << ": a second load() gives a different abstract "
             << "representation" << std::endl;
   ok = false;
   }
  }
 catch( std::exception & e ) {
  std::cout << classname << ": " << e.what() << std::endl;
  ok = false;
  }

 delete block;

 if( ok )
  std::cout << classname << ": OK" << std::endl;
 return( ok );
 }

/*--------------------------------------------------------------------------*/
/// the optimum of the subproblem of sb with costs lz (zeta), l3 (threshold)
/// and l (xi[][], row-wise), by enumeration

static double brute_force( SatelliteBlock * sb , double lz , double l3 ,
                           const std::vector< double > & l )
{
 const auto n = sb->get_n();
 const auto t = sb->get_t();
 const auto nt = n * t;
 const double thmax = sb->get_theta();
 double best = 0;  // the satellite inactive
 for( Block::Index c = 0 ; c < sb->get_numOrbit() ; ++c )
  for( unsigned S = 1 ; S < ( 1u << nt ) ; ++S ) {
   double need = thmax / 20;
   double cost = lz;
   for( Block::Index k = 0 ; k < nt ; ++k )
    if( S & ( 1u << k ) ) {
     need = std::max( need , std::max(
                       sb->get_Delta_lat( c , k / t , k % t ) ,
                       sb->get_Delta_long( c , k / t , k % t ) ) );
     cost += l[ k ];
     }
   if( need > thmax )
    continue;
   cost += l3 * ( l3 >= 0 ? need : thmax );
   best = std::min( best , cost );
   }
 return( best );
 }

/*--------------------------------------------------------------------------*/
/// the SatelliteSolver against brute_force() on a SatelliteBlock in memory

static bool check_satellite_solver( void )
{
 const Block::Index n = 2 , t = 2 , C = 3;
 boost::multi_array< double , 3 > lat( boost::extents[ n ][ t ][ C ] );
 boost::multi_array< double , 3 > lng( boost::extents[ n ][ t ][ C ] );
 std::mt19937 rg( 7 );
 std::uniform_real_distribution< double > dd( 0 , 1.5 );
 for( auto p = lat.data() ; p != lat.data() + lat.num_elements() ; )
  *(p++) = dd( rg );
 for( auto p = lng.data() ; p != lng.data() + lng.num_elements() ; )
  *(p++) = dd( rg );
 // target 0 is close to orbit 0 at time stamp 0
 lat[ 0 ][ 0 ][ 0 ] = 0.1;
 lng[ 0 ][ 0 ][ 0 ] = 0.08;

 auto sb = new SatelliteBlock();
 sb->load( n , 1 , t , 500 , 1 , C , 0.5 , lat , lng ,
           std::vector< double >( n , 1 ) );
 sb->generate_abstract_variables();
 sb->generate_abstract_constraints();
 sb->generate_objective();
 auto obj = static_cast< FRealObjective * >( sb->get_objective() );

 auto ss = new SatelliteSolver();
 sb->register_Solver( ss );

 std::uniform_real_distribution< double > dc( -2 , 2 );
 SimpleConfiguration< double > eps( 1e-9 );
 bool ok = true;
 for( int r = 0 ; r < 200 ; ++r ) {
  // the first costs make a threshold below the largest one optimal
  double lz = 0 , l3 = 10;
  std::vector< double > l = { -3 , 1 , 1 , 1 };
  if( r ) {
   lz = dc( rg );
   l3 = 3 * dc( rg );
   for( auto & lk : l )
    lk = 2 * dc( rg );
   }

  LinearFunction::v_coeff_pair p;
  p.emplace_back( sb->i2p_z() , lz );
  p.emplace_back( sb->i2p_theta() , l3 );
  for( Block::Index k = 0 ; k < n * t ; ++k )
   p.emplace_back( sb->i2p_r( k / t , k % t ) , l[ k ] );
  obj->set_function( new LinearFunction( std::move( p ) , 0 ) , eNoMod );

  const double bf = brute_force( sb , lz , l3 , l );
  if( ( ss->compute() != Solver::kOK ) ||
      ( std::abs( ss->get_lb() - bf ) > 1e-9 ) ||
      ( std::abs( ss->get_ub() - bf ) > 1e-9 ) ) {
   std::cout << "SatelliteSolver: round " << r << ", value "
             << ss->get_lb() << " instead of " << bf << std::endl;
   ok = false;
   continue;
   }

  ss->get_var_solution();
  obj->compute();
  if( ( ! sb->is_feasible( true , & eps ) ) ||
      ( std::abs( obj->value() - bf ) > 1e-9 ) ) {
   std::cout << "SatelliteSolver: round " << r << ", the solution is "
             << "infeasible or has value " << obj->value() << " instead "
             << "of " << bf << std::endl;
   ok = false;
   }
  }

 sb->unregister_Solver( ss );
 delete ss;
 delete sb;

 if( ok )
  std::cout << "SatelliteSolver: OK" << std::endl;
 return( ok );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 // the directory of the instances, data/txt of the module by default
 const std::string data = argc > 1 ? argv[ 1 ] : "../data/txt";

 bool ok = check( "ConstellationBlock" , data + "/inputheur-const" );
 ok = check( "DiscreteConstellationBlock" , data + "/inputheur-const" ) && ok;
 ok = check( "MultiTargetBlock" , data + "/inputheur-target" ) && ok;
 ok = check_satellite_solver() && ok;

 if( ok )
  std::cout << "SatellitesBlock: all tests passed" << std::endl;
 else
  std::cout << "SatellitesBlock: some test failed" << std::endl;

 return( ok ? 0 : 1 );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- End File test.cpp -----------------------------*/
/*--------------------------------------------------------------------------*/
