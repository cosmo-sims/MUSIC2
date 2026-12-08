/*
 
 transfer_camb.cc - This file is part of MUSIC -
 a code to generate multi-scale initial conditions 
 for cosmological simulations 
 
 Copyright (C) 2010  Oliver Hahn
 
 */

#include "transfer_function.hh"

class transfer_MUSIC_plugin : public transfer_function_plugin
{
	
private:
	std::string m_filename_Pk, m_filename_Tk;
	std::vector<double> m_tab_k, m_tab_Tk_tot, m_tab_Tk_cdm, m_tab_Tk_baryon, m_tab_Tvk_cdm, m_tab_Tvk_baryon, m_tab_Tvk_tot;
	gsl_interp_accel *acc_dtot, *acc_dcdm, *acc_dbaryon, *acc_theta_cdm, *acc_theta_baryon, *acc_theta_tot;
	gsl_spline *spline_dtot, *spline_dcdm, *spline_dbaryon, *spline_theta_cdm, *spline_theta_baryon, *spline_theta_tot;
	double m_Omega_m, m_Omega_b;
	
	
	
	void read_table( void ){
#ifdef WITH_MPI
		if( MPI::COMM_WORLD.Get_rank() == 0 ){
#endif
			std::cerr 
			<< " - reading tabulated transfer function data from file \n"
			<< "    \'" << m_filename_Tk << "\'\n";
			
			std::string line;
			std::ifstream ifs( m_filename_Tk.c_str() );
			
			if(! ifs.good() )
				throw std::runtime_error("Could not find transfer function file \'"+m_filename_Tk+"\'");
			
			m_tab_k.clear();
			m_tab_Tk_tot.clear();
			m_tab_Tk_cdm.clear();
			m_tab_Tk_baryon.clear();
			m_tab_Tvk_cdm.clear();
			m_tab_Tvk_baryon.clear();
			m_tab_Tvk_tot.clear();
			
			//.. read until the stream is exhausted; this also keeps a last row without trailing newline
			while( std::getline(ifs,line) ){
				
				//.. skip blank lines
				if( line.find_first_not_of(" \t\r") == std::string::npos ) continue;
				
				std::stringstream ss(line);
				
				double k, Tkc, Tkb, Tktot, Tkvc, Tkvb;
				ss >> k;
				ss >> Tktot;
				ss >> Tkc;
				ss >> Tkb;
				ss >> Tkvc;
				ss >> Tkvb;
                
                // store log(k)
                m_tab_k.push_back( log10(k) );
                
                // total matter velocity TF: mass-weighted mean of the cdm and baryon ones (as in the camb_file plugin)
                double Tkvtot = ( m_Omega_b < 1e-6 )? Tkvc : ((m_Omega_m-m_Omega_b)*Tkvc+m_Omega_b*Tkvb)/m_Omega_m;
                
                // store linear TF values now, will take logs later
				m_tab_Tk_tot.push_back( Tktot );
				m_tab_Tk_baryon.push_back( Tkb );
				m_tab_Tk_cdm.push_back( Tkc );
				m_tab_Tvk_cdm.push_back( Tkvc );
				m_tab_Tvk_baryon.push_back( Tkvb );
				m_tab_Tvk_tot.push_back( Tkvtot );
			}
            
            if( m_tab_k.size() < 3 )
                throw std::runtime_error("Transfer function file \'"+m_filename_Tk+"\' contains fewer than 3 data rows");
            
            // take logarithms, if TF not positive, continue from the last positive point (k_p,T_p) at smaller k
            // with T_p*(k_p/k)^2 (before the first positive point: constant continuation from it; tiny value
            // for a column that is nowhere positive, e.g. an unused baryon column) ...
            // this should disappear again upon integration with linger++
            auto take_log = [&]( std::vector<double>& tab ){
                double Tp = -1.0, kp2 = -1.0;
                for( size_t i=0; i<tab.size(); ++i )
                    if( tab[i] > 0.0 ){ Tp = tab[i]; break; }
                for( size_t i=0; i<tab.size(); ++i )
                {
                    const double k2 = pow(10.0,2.0*m_tab_k[i]);   // k^2
                    if( tab[i] > 0.0 ){ Tp = tab[i]; kp2 = k2; tab[i] = log10( tab[i] ); }
                    else if( kp2 > 0.0 ) tab[i] = log10( Tp*kp2/k2 );
                    else if( Tp > 0.0 )  tab[i] = log10( Tp );
                    else                 tab[i] = -30.0;
                }
            };
            take_log( m_tab_Tk_tot );
            take_log( m_tab_Tk_cdm );
            take_log( m_tab_Tk_baryon );
            take_log( m_tab_Tvk_cdm );
            take_log( m_tab_Tvk_baryon );
            take_log( m_tab_Tvk_tot );
			
			ifs.close();			
#ifdef WITH_MPI
		}
		
		unsigned n=m_tab_k.size();
		MPI::COMM_WORLD.Bcast( &n, 1, MPI_UNSIGNED, 0 );
		
		if( MPI::COMM_WORLD.Get_rank() > 0 ){
			m_tab_k.assign(n,0);
			m_tab_Tk_tot.assign(n,0);
			m_tab_Tk_cdm.assign(n,0);
			m_tab_Tk_baryon.assign(n,0);
			m_tab_Tvk_cdm.assign(n,0);
			m_tab_Tvk_baryon.assign(n,0);
			m_tab_Tvk_tot.assign(n,0);
		}
		
		MPI::COMM_WORLD.Bcast( &m_tab_k[0],  n, MPI_DOUBLE, 0 );
		MPI::COMM_WORLD.Bcast( &m_tab_Tk_tot[0], n, MPI_DOUBLE, 0 );
		MPI::COMM_WORLD.Bcast( &m_tab_Tk_cdm[0], n, MPI_DOUBLE, 0 );
		MPI::COMM_WORLD.Bcast( &m_tab_Tk_baryon[0], n, MPI_DOUBLE, 0 );
		MPI::COMM_WORLD.Bcast( &m_tab_Tvk_cdm[0], n, MPI_DOUBLE, 0 );
		MPI::COMM_WORLD.Bcast( &m_tab_Tvk_baryon[0], n, MPI_DOUBLE, 0 );
		MPI::COMM_WORLD.Bcast( &m_tab_Tvk_tot[0], n, MPI_DOUBLE, 0 );
#endif
		
	}
	
public:
	transfer_MUSIC_plugin( config_file& cf, const cosmology::parameters& cp )
	: transfer_function_plugin( cf, cp )
	{
		m_filename_Tk = pcf_->get_value<std::string>("cosmology","transfer_file");
		m_Omega_m = cp["Omega_m"];
		m_Omega_b = cp["Omega_b"];
		
		read_table( );
		
		acc_dtot = gsl_interp_accel_alloc();
		acc_dcdm = gsl_interp_accel_alloc();
		acc_dbaryon = gsl_interp_accel_alloc();
		acc_theta_cdm = gsl_interp_accel_alloc();
		acc_theta_baryon = gsl_interp_accel_alloc();
		acc_theta_tot = gsl_interp_accel_alloc();
		
		spline_dtot = gsl_spline_alloc( gsl_interp_cspline, m_tab_k.size() );
		spline_dcdm = gsl_spline_alloc( gsl_interp_cspline, m_tab_k.size() );
		spline_dbaryon = gsl_spline_alloc( gsl_interp_cspline, m_tab_k.size() );
		spline_theta_cdm = gsl_spline_alloc( gsl_interp_cspline, m_tab_k.size() );
		spline_theta_baryon = gsl_spline_alloc( gsl_interp_cspline, m_tab_k.size() );
		spline_theta_tot = gsl_spline_alloc( gsl_interp_cspline, m_tab_k.size() );
		
		gsl_spline_init (spline_dtot, &m_tab_k[0], &m_tab_Tk_tot[0], m_tab_k.size() );
		gsl_spline_init (spline_dcdm, &m_tab_k[0], &m_tab_Tk_cdm[0], m_tab_k.size() );
		gsl_spline_init (spline_dbaryon, &m_tab_k[0], &m_tab_Tk_baryon[0], m_tab_k.size() );
		gsl_spline_init (spline_theta_cdm, &m_tab_k[0], &m_tab_Tvk_cdm[0], m_tab_k.size() );
		gsl_spline_init (spline_theta_baryon, &m_tab_k[0], &m_tab_Tvk_baryon[0], m_tab_k.size() );
		gsl_spline_init (spline_theta_tot, &m_tab_k[0], &m_tab_Tvk_tot[0], m_tab_k.size() );
		
		tf_distinct_ = true;
		tf_withvel_  = true;
	}
	
	~transfer_MUSIC_plugin()
	{
		gsl_spline_free (spline_dtot);
		gsl_spline_free (spline_dcdm);
		gsl_spline_free (spline_dbaryon);
		gsl_spline_free (spline_theta_cdm);
		gsl_spline_free (spline_theta_baryon);
		gsl_spline_free (spline_theta_tot);
		
		gsl_interp_accel_free (acc_dtot);
		gsl_interp_accel_free (acc_dcdm);
		gsl_interp_accel_free (acc_dbaryon);
		gsl_interp_accel_free (acc_theta_cdm);
		gsl_interp_accel_free (acc_theta_baryon);
		gsl_interp_accel_free (acc_theta_tot);
	}
	
	inline double extrap_left( double k, const tf_type& type ) const
	{
		if( k<1e-8 )
			return 1.0;
		
		double v1(1.0), v2(1.0);
		switch( type )
		{
			case delta_cdm:
				v1 = m_tab_Tk_cdm[0];
				v2 = m_tab_Tk_cdm[1];
				break;
			case delta_baryon:
				v1 = m_tab_Tk_baryon[0];
				v2 = m_tab_Tk_baryon[1];
				break;
			case theta_cdm:
				v1 = m_tab_Tvk_cdm[0];
				v2 = m_tab_Tvk_cdm[1];
				break;
			case theta_baryon:
				v1 = m_tab_Tvk_baryon[0];
				v2 = m_tab_Tvk_baryon[1];
				break;
			case theta_matter:
				v1 = m_tab_Tvk_tot[0];
				v2 = m_tab_Tvk_tot[1];
				break;
			case delta_matter: 
				v1 = m_tab_Tk_tot[0];
				v2 = m_tab_Tk_tot[1];
				break;
				
			default:
				throw std::runtime_error("Invalid type requested in transfer function evaluation");
		}
		
		double lk = log10(k);
		double dk = m_tab_k[1]-m_tab_k[0];
		double delk = lk-m_tab_k[0];
		
		//double xi = (v2-v1)/dk;
		return pow(10.0,(v2-v1)/dk*(delk)+v1);
	}
	
	inline double extrap_right( double k, const tf_type& type ) const
	{
		double v1(1.0), v2(1.0);
		
		int n=m_tab_k.size()-1, n1=n-1;
		switch( type )
		{
			case delta_cdm:
				v1 = m_tab_Tk_cdm[n1];
				v2 = m_tab_Tk_cdm[n];
				break;
			case delta_baryon:
				v1 = m_tab_Tk_baryon[n1];
				v2 = m_tab_Tk_baryon[n];
				break;
			case theta_cdm:
				v1 = m_tab_Tvk_cdm[n1];
				v2 = m_tab_Tvk_cdm[n];
				break;
			case theta_baryon:
				v1 = m_tab_Tvk_baryon[n1];
				v2 = m_tab_Tvk_baryon[n];
				break;
			case theta_matter:
				v1 = m_tab_Tvk_tot[n1];
				v2 = m_tab_Tvk_tot[n];
				break;
			case delta_matter: 
				v1 = m_tab_Tk_tot[n1];
				v2 = m_tab_Tk_tot[n];
				break;
				
			default:
				throw std::runtime_error("Invalid type requested in transfer function evaluation");
		}
		
		double lk = log10(k);
		double dk = m_tab_k[n]-m_tab_k[n1];
		double delk = lk-m_tab_k[n];
		
		//double xi = (v2-v1)/dk;
		return pow(10.0,(v2-v1)/dk*(delk)+v2);
	}
	
	inline double compute( double k, tf_type type ) const{
		
		double lk = log10(k);
		
		//if( lk<m_tab_k[1])
		//	return 1.0;
		
		//if( lk>m_tab_k[m_tab_k.size()-2] );
		//	return m_tab_Tk_cdm[m_tab_k.size()-2]/k/k;
		
		if( k<get_kmin() )
			return extrap_left(k, type );
		
		if( k>get_kmax() )
			return extrap_right(k,type );
		
		
		switch( type )
		{
			case delta_cdm:
				return pow(10.0, gsl_spline_eval (spline_dcdm, lk, acc_dcdm) );
			case delta_baryon:
				return pow(10.0, gsl_spline_eval (spline_dbaryon, lk, acc_dbaryon) );
			case theta_cdm:
				return pow(10.0, gsl_spline_eval (spline_theta_cdm, lk, acc_theta_cdm) );
			case theta_baryon:
				return pow(10.0, gsl_spline_eval (spline_theta_baryon, lk, acc_theta_baryon) );
			case theta_matter:
				return pow(10.0, gsl_spline_eval (spline_theta_tot, lk, acc_theta_tot) );
			case delta_matter: 
				return pow(10.0, gsl_spline_eval (spline_dtot, lk, acc_dtot) );
				
			default:
				throw std::runtime_error("Invalid type requested in transfer function evaluation");
		}
		
		return 1.0;
	}
	
	inline double get_kmin( void ) const{
		return pow(10.0,m_tab_k[0]);
	}
	
	inline double get_kmax( void ) const{
		return pow(10.0,m_tab_k[m_tab_k.size()-1]);
	}
	
};

namespace{
	transfer_function_plugin_creator_concrete< transfer_MUSIC_plugin > creator("music");
}


