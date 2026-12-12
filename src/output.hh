// This file is part of MUSIC
// A software package to generate ICs for cosmological simulations
// Copyright (C) 2010-2024 by Oliver Hahn
// 
// monofonIC is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
// 
// monofonIC is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
// 
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.

#ifndef __OUTPUT_HH
#define __OUTPUT_HH

#include <string>
#include <map>
#include <stdexcept>

#include "general.hh"
#include "mesh.hh"


/*!
 * @class output_plugin
 * @brief abstract base class for output plug-ins
 *
 * This class provides the abstract base class for all output plug-ins.
 * All output plug-ins need to derive from it and implement the purely
 * virtual member functions.
 */
class output_plugin
{
protected:
	
	//! reference to the config_file object that holds all configuration options
	config_file& cf_;
	
	//! output file or directory name
	std::string fname_;
	
	//! minimum refinement level
	unsigned levelmin_;
	
	//! maximum refinement level
	unsigned levelmax_;
	
	std::vector<unsigned> 
		offx_,		//!< vector describing the x-offset of each level
		offy_,		//!< vector describing the y-offset of each level
		offz_,		//!< vector describing the z-offset of each level
		sizex_,		//!< vector describing the extent in x of each level
		sizey_,		//!< vector describing the extent in y of each level
		sizez_;		//!< vector describing the extent in z of each level
	
	//! quick access function to query properties of the refinement grid from the configuration options
	/*! @param name	name of the config property
	 *  @param icomp component index (0=x, 1=y, 2=z)
	 *  @param oit output iterator (e.g. std::back_inserter for vectors)
	 */
	template< typename output_iterator >
	void query_grid_prop( std::string name, int icomp, output_iterator oit )
	{
		char str[128];
		for( unsigned i=levelmin_; i<=levelmax_; ++i )
		{
			snprintf( str, 128, "%s(%u,%d)", name.c_str(), i, icomp );
			*oit = cf_.get_value<unsigned>( "setup", str );
			++oit;
		}
	}
	
public:
	
	//! constructor
	explicit output_plugin( config_file& cf )
	: cf_(cf)
	{ 
		fname_		= cf.get_value<std::string>("output","filename");
		levelmin_	= cf.get_value<unsigned>( "setup", "levelmin" );
		levelmax_	= cf.get_value<unsigned>( "setup", "levelmax" );

		query_grid_prop( "offset", 0, std::back_inserter(offx_) );
		query_grid_prop( "offset", 1, std::back_inserter(offy_) );
		query_grid_prop( "offset", 2, std::back_inserter(offz_) );
		
		query_grid_prop( "size", 0, std::back_inserter(sizex_) );
		query_grid_prop( "size", 1, std::back_inserter(sizey_) );
		query_grid_prop( "size", 2, std::back_inserter(sizez_) );
	}
	
	//! destructor
	virtual ~output_plugin()
	{ }
	
	//! purely virtual prototype to write the masses for each dark matter particle
	virtual void write_dm_mass( const grid_hierarchy& gh ) = 0;
	
	//! purely virtual prototype to write the dark matter density field 
	virtual void write_dm_density( const grid_hierarchy& gh ) = 0;
	
	//! purely virtual prototype to write the dark matter gravitational potential (from which displacements are computed in 1LPT)
	virtual void write_dm_potential( const grid_hierarchy& gh ) = 0;
	
	//! purely virtual prototype to write dark matter particle velocities
	virtual void write_dm_velocity( int coord, const grid_hierarchy& gh ) = 0;
	
	//! purely virtual prototype to write dark matter particle positions
	virtual void write_dm_position( int coord, const grid_hierarchy& gh ) = 0;

	//! purely virtual prototype to write the baryon velocities
	virtual void write_gas_velocity( int coord, const grid_hierarchy& gh ) = 0;

	//! purely virtual prototype to write the baryon coordinates
	virtual void write_gas_position( int coord, const grid_hierarchy& gh ) = 0;
	
	//! purely virtual prototype to write the baryon density field
	virtual void write_gas_density( const grid_hierarchy& gh )  = 0;
	
	//! purely virtual prototype to write the baryon gravitational potential (from which displacements are computed in 1LPT)
	virtual void write_gas_potential( const grid_hierarchy& gh )  = 0;
	
	//! purely virtual prototype for all things to be done at the very end
	virtual void finalize( void ) = 0;
};

/*!
 * @brief implements abstract factory design pattern for output plug-ins
 */
struct output_plugin_creator
{
	//! create an instance of a plug-in
	virtual output_plugin * create( config_file& cf ) const = 0;
	
	//! destroy an instance of a plug-in
	virtual ~output_plugin_creator() { }
};

//! process id of this run; used to make temporary file names unique per run
long music_run_id();

//! remove all temporary files (___ic_temp_<pid>_*.bin) created by this run in the current directory
void remove_temp_files();

//! create an output directory; an already existing one is fine, any other failure throws a std::runtime_error
void make_output_directory( const std::string& dirname );

//! log an error and throw a std::runtime_error if a stream used to write a file is in a failed state
template< typename stream_t >
inline void check_output_stream( const stream_t& s, const std::string& fname )
{
	if( s.fail() )
	{
		music::elog.Print("I/O error while writing file \'%s\' (missing directory, no permission or disk full?)", fname.c_str());
		throw std::runtime_error(std::string("I/O error while writing file \'") + fname + "\'");
	}
}

//! maps the name of a plug-in to a pointer of the factory pattern 
std::map< std::string, output_plugin_creator *>& get_output_plugin_map();

//! print a list of all registered output plug-ins
void print_output_plugins();

/*!
 * @brief concrete factory pattern for output plug-ins
 */
template< class Derived >
struct output_plugin_creator_concrete : public output_plugin_creator
{
	//! register the plug-in by its name
	output_plugin_creator_concrete( const std::string& plugin_name )
	{
		get_output_plugin_map()[ plugin_name ] = this;
	}
	
	//! create an instance of the plug-in
	output_plugin * create( config_file& cf ) const
	{
		return new Derived( cf );
	}
};

//! failsafe version to select the output plug-in
output_plugin *select_output_plugin( config_file& cf );

#endif // __OUTPUT_HH
