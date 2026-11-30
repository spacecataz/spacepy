#!/usr/bin/env python
'''
Classes, functions, and methods for reading, writing, and plotting output
from the Ridley Ionosphere Model (RIM) and the similar legacy code,
Ridley Serial.

Copyright 2010 Los Alamos National Security, LLC.
'''

import numpy as np
import matplotlib.pyplot as plt
from spacepy.plot import set_target
from spacepy.pybats import PbData, dmarray


def get_iono_cb(ct_name='bwr'):
    '''
    Several custom colorbars used by RIM and AMIE have become standard when
    visualizing data from these models.  These are 'blue_white_red' and
    'white_red', used for data that have positive and negative values and
    for data that have only positive values, respectively.  This function
    builds and returns these colorbars when called with the initials of the
    color table name as the only argument.

    Other Parameters
    ================
    ct_name : str
       Select the color table.  Can be 'bwr' for blue-white-red or 'wr' for
       white-red.  Defaults to 'bwr'.

    Examples
    ========
    >>> bwr_map = get_iono_cb('bwr')
    >>> wr_map  = get_iono_cb('wr')

    '''

    from matplotlib.colors import LinearSegmentedColormap as lsc

    if ct_name == 'bwr':
        table = {
            'red':   [(0., 0., 0.), (.34, 0., 0.), (.5, 1., 1.), (1., 1., 1.)],
            'green': [(0., 0., 0.), (.35, 1., 1.),
                      (.66, 1., 1.), (1., 0., 0.)],
            'blue':  [(0., 1., 1.), (.5, 1., 1.), (.66, 0., 0.),
                      (.85, 0., 0.), (1., .1, .1)]
            }
        cmap = lsc('blue_white_red', table)
    elif ct_name == 'wr':
        table = {
            'red':   [(0., 1., 1.), (1., 1., 1.)],
            'green': [(0., 1., 1.), (1., 0., 0.)],
            'blue':  [(0., 1., 1.), (1., .0, .0)]
            }
        cmap = lsc('white_red', table)

    return cmap


def tex_label(varname):
    '''
    Many variable names used in the Ridley Ionosphere Model look much better
    in LaTeX format with their proper Greek letters.  This function takes
    a variable name, and if it is recognized, returns a properly formatted
    string that uses MatPlotLib's MathText functionality to display the
    proper characters.  If it is not recognized, the varname is returned.

    Parameters
    ==========
    varname : string
       The variable to convert to a LaTeX label.

    Examples
    ========
    >>>tex_label('n_phi')
    '\\Phi_{Ionosphere}'
    >>>tex_label('Not Recognized')
    'Not Recognized'

    '''

    if varname[:2] == 'n_' or varname[:2] == 's_':
        varname = varname[2:]

    known = {
        'phi': r'$\Phi_{Ionosphere}$',
        'sigmah': r'$\sigma_{Hall}$',
        'sigmap': r'$\sigma_{Peder}$',
        'jr': r'$J_{radial}$',
        'mA/m^2': r'$\mu A/m^{2}$',
        'W/m2': r'$W/m^2$',
        'eV': '$eV$'
        }

    if varname in known:
        label = known[varname]
    else:
        label = varname

    return label


def calc_fov(lat=0.0, alt=110.0, elev=10.0):
    '''
    This function calculates the half-angle of field-of-view of a
    ground all-sky camera station that is `height` off of the ground and
    corrects for latitude effects.


    Parameters
    ----------
    lat : float, defaults to 0
        Latitude of observing station, in degrees.
    alt : float, defaults to 110.0
        Height of image from the ground, in km.
    elev : float, defaults to 10.0
        The elevation of the edge of the image above the horizon, in degrees.

    Returns
    -------
    dlon, dlat : float
        Width of the view in lat/lon given the input latitude.
    rho : float
        The radius of the FOV, where rho = sqrt(lat**2 + lon**2)
    '''

    # Set Earth radius:
    Re = 6378.14

    # Convert degrees to radians.
    elev *= np.pi/180.
    lat *= np.pi/180.

    # View circle radius, in km:
    rho0 = alt * (2*Re + alt) / (2*Re*np.sin(elev))

    # View circle radius at height:
    rho = alt * (2*Re + alt) / (2*Re*np.sin(elev) + rho0)

    # Calculate dlat, dlon:
    dlat, dlon = 180/np.pi * rho / Re, 180/np.pi * rho / (Re * np.cos(lat))

    return dlon, dlat


class Iono(PbData):
    '''
    A class for handling 2D output from the Ridley Ionosphere Model.
    Instantiate an object as follows:

    >>> iono = rim.Iono('filename.idl')

    ...where filename.idl is the name of a RIM 2D output file.
    '''

    def __init__(self, infile, *args, **kwargs):
        super(Iono, self).__init__(*args, **kwargs)
        self.attrs['file'] = infile
        self.readascii()

        # Create a list of variables sans hemisphere prefix:
        self.namevar = []
        for x in self.keys():
            variable = x[2:]
            if variable in ['theta', 'psi']:
                continue
            if variable not in self.namevar:
                self.namevar.append(variable)

    def readascii(self):
        '''
        Read an ascii ".idl" output file and load the contents into the object.
        '''

        import re
        import datetime as dt
        from numpy import zeros, reshape
        import gzip

        # slurp entire file.
        if self.attrs['file'][-3:] == '.gz':
            try:
                infile = gzip.open(self.attrs['file'], 'rt')
            except ValueError:  # Python2.7 (Windows) compatibility
                infile = gzip.open(self.attrs['file'])
        else:
            infile = open(self.attrs['file'], 'r')
        raw = infile.readlines()
        infile.close()

        # Parse header
        title = raw[raw.index('TITLE\n')+1]
        self.attrs['title'] = title[title.index('"')+1:title.rindex('"')]

        i = raw.index('NUMERICAL VALUES\n')
        self.attrs['nvars'] = int(raw[i+1].split()[0])
        self.attrs['ntheta'] = int(raw[i+2].split()[0])
        self.attrs['nphi'] = int(raw[i+3].split()[0])

        # Convenience:
        nphi, ntheta = self.attrs['nphi'], self.attrs['ntheta']

        i = raw.index('TIME\n')
        self.attrs['time'] = dt.datetime(
            int(raw[i+1].split()[0]),       # year
            int(raw[i+2].split()[0]),       # month
            int(raw[i+3].split()[0]),       # day
            int(raw[i+4].split()[0]),       # hour
            int(raw[i+5].split()[0]),       # min
            int(raw[i+6].split()[0]),       # sec
            int(raw[i+7].split()[0])*1000,  # microsec
            tzinfo=dt.timezone.utc)         # UTC time.

        i = raw.index('SIMULATION\n')
        self.attrs['iter'] = int(raw[i+1].split()[0])
        self.attrs['simtime'] = float(raw[i+2].split()[0])

        i = raw.index('DIPOLE TILT\n')
        self.tilt = zeros(2)
        self.tilt[0] = float(raw[i+1].split()[0])
        self.tilt[1] = float(raw[i+2].split()[0])

        i = raw.index('VARIABLE LIST\n')
        namevar = []
        units = {}
        for j in range(i+1, i+self.attrs['nvars']+1):
            match = re.match(r'\s*\d+\s+([\w\s\W]+)\[([\w\s\W]+)\]', raw[j])
            if match:
                name = (match.group(1).strip()).lower()
                namevar.append(name)
                units[name] = match.group(2).strip()
            else:
                raise ValueError('Could not parse %s' % raw[j])

        # ## Read all data ###
        # Create data arrays
        nPts = self.attrs['ntheta']*self.attrs['nphi']
        for key in namevar:
            self['n_'+key] = dmarray(zeros(nPts), {'units': units[key]})
            self['s_'+key] = dmarray(zeros(nPts), {'units': units[key]})
        i = raw.index('BEGIN NORTHERN HEMISPHERE\n')+1

        # Some compilers insert line breaks automatically when fortran format
        # string is not adequately specified.  Let's see if that's the
        # case here: how many lines does it take to cover all variables?
        nvars, nvarline, nwrap = len(namevar), 0, 0
        while nvarline < nvars:
            nvarline += len(raw[i+nwrap].split())
            nwrap += 1

        # Fill data arrays:
        for j in range(nPts):
            # Build list of variables; accounting for line-wrapping:
            parts = []
            iLine = i + j*nwrap
            for iwrap in range(nwrap):
                parts += raw[iLine+iwrap].split()
            for k in range(self.attrs['nvars']):
                self['n_'+namevar[k]][j] = parts[k]
        i = raw.index('BEGIN SOUTHERN HEMISPHERE\n')+1
        for j in range(nPts):
            parts = []
            iLine = i + j*nwrap
            for iwrap in range(nwrap):
                parts += raw[iLine+iwrap].split()
            for k in range(self.attrs['nvars']):
                self['s_'+namevar[k]][j] = parts[k]

        # Create 2-D arrays.
        for key in namevar:
            nkey, skey = 'n_'+key, 's_'+key
            self[nkey] = reshape(self[nkey], (ntheta, nphi), order='F')
            self[skey] = reshape(self[skey], (ntheta, nphi), order='F')

        # Some extra grid info:
        self.dlon = self['n_psi'][0, 3]-self['n_psi'][0, 2]
        self.dlat = self['n_theta'][3, 0]-self['n_theta'][2, 0]

    def calc_xyz(self):
        '''
        Calculate X, Y, and Z coordinates given the SM lat/lon.
        '''

        # if 'n_x' in self:
        #     return

        d2r = np.pi/180.
        self['n_x'] = np.sin(d2r*self['n_theta']) * np.cos(d2r*self['n_psi'])
        self['n_y'] = np.sin(d2r*self['n_theta']) * np.sin(d2r*self['n_psi'])
        self['n_z'] = np.cos(d2r*self['n_theta'])

        self['s_x'] = np.sin(d2r*self['s_theta']) * np.cos(d2r*self['s_psi'])
        self['s_y'] = np.sin(d2r*self['s_theta']) * np.sin(d2r*self['s_psi'])
        self['s_z'] = np.cos(d2r*self['s_theta'])

    def calc_geo_coords(self):
        '''
        Calculate geographic latitude and longitude based on the SM lat/lon
        used in the Ridley Ionosphere Model.
        '''

        from spacepy.time import Ticktock
        from spacepy import coordinates as coord

        # Do not duplicate work:
        if 'n_glon' in self:
            return

        # Get info from self:
        shape = self['n_theta'].shape
        npts = self['n_theta'].size

        # Create coordinate object and rotate coords in both hemispheres:
        for h in ('n_', 's_'):
            if h+'x' not in self:
                self.calc_xyz()
            x = self[h+'x'].flatten()
            y = self[h+'y'].flatten()
            z = self[h+'z'].flatten()
            points = np.array([x, y, z]).transpose()

            cvals = coord.Coords(points, 'SM', 'car')
            cvals.ticks = Ticktock(npts*[self.attrs['time']], 'UTC')
            geo = cvals.convert('GEO', 'sph')

            self[h+'glat'] = dmarray(geo.data[:, 1].reshape(shape),
                                     {'units: degrees'})
            self[h+'glon'] = dmarray(geo.data[:, 2].reshape(shape),
                                     {'units: degrees'})

    def calc_j(self):
        '''
        Calculate total horizontal current as related values.  Each will be
        stored into *self* using the typical key-value approach.  Calculations
        are done for both the northern and southern hemisphere with the
        appropriate prefixes (``n_`` and ``s_``) applied to each key.


        ====== ====================================================
        key    Description
        ====== ====================================================
        j      Total horizontal current, $sqrt(jx^2+jy^2+jz^2)$
        jphi   Azimuthal current, positive values are eastward.
        ====== ====================================================

        Returns
        =======
        True

        Examples
        ========
        >>> f = 'spacepy/tests/data/pybats_test/it000321_104510_000.idl.gz'
        >>> a = rim.Iono(f)
        >>> a.calc_j()
        >>> print(a['n_jphi'])

        '''

        # Do not duplicate work:
        if 'n_jphi' in self:
            return

        # Loop over hemispheres:
        for h in ('n_', 's_'):
            # Calculate total horizontal current
            self[h+'j'] = np.sqrt(self[h+'jx']**2
                                  + self[h+'jy']**2
                                  + self[h+'jz']**2)

            # Calculate total azimuthal current (i.e., electrojets):
            self[h+'jphi'] = self[h+'jy'] * np.cos(np.pi/180. * self[h+'psi'])\
                - self[h+'jx'] * np.sin(np.pi/180. * self[h+'psi'])

        # Add to list of variables:
        self.namevar += ['j', 'jphi']

        return True

    def calc_I(self):
        '''
        Integrate radial current to get the following values:
        I:     The total radial current over one hemisphere.
        Iup:   The total upward current over one hemisphere.
        Idown: The total downward current over one hemisphere.

        Values are stored in the object with the prefix ``n_`` or ``s_``
        to indicate the hemisphere and may be accessed via self['n_I'], etc.

        Values are stored in units of mega Amps.

        Returns
        =======
        True


        Examples
        ========
        >>> f = 'spacepy/tests/data/pybats_test/it000321_104510_000.idl.gz'
        >>> a = rim.Iono(f)
        >>> a.calc_I()
        >>> print(a['n_Iup'])

        '''

        # Calculate some physically meaningful values/units
        units = 1E-6*1E-6  # micro amps to amps, amps to MegaAmps
        R = (6371.0+110.0) * 1000.0  # Radius of Earth + iono altitude
        dTheta = np.pi*self.dlat/180.
        dPhi = np.pi*self.dlon/180.

        # -----NORTHERN HEMISPHERE-----
        # Get relevant values:
        colat = self['n_theta']*np.pi/180.
        integrand = self['n_jr']*np.sin(colat)*dTheta*dPhi
        # Get locations of "up" and "down"
        loc_up = self['n_jr'] > 0
        loc_do = self['n_jr'] < 0
        self['n_I'] = units*R**2 * np.sum(integrand)
        self['n_Iup'] = units*R**2 * np.sum(integrand[loc_up])
        self['n_Idown'] = units*R**2 * np.sum(integrand[loc_do])

        # -----SOUTHERN HEMISPHERE-----
        # Get relevant values:
        colat = self['s_theta']*np.pi/180.
        integrand = self['s_jr']*np.sin(colat)*dTheta*dPhi
        # Get locations of "up" and "down"
        loc_up = self['s_jr'] > 0
        loc_do = self['s_jr'] < 0
        self['s_I'] = units*R**2 * np.sum(integrand)
        self['s_Iup'] = units*R**2 * np.sum(integrand[loc_up])
        self['s_Idown'] = units*R**2 * np.sum(integrand[loc_do])

    def add_contour(self, varname, target=None, n=50, maxz=False,
                    dolines=False, dofill=True, cmap=False, add_cbar=False,
                    label=None, loc=111, xticksize=12, yticksize=12,
                    max_colat=40, lc='k', lw=1., **kwargs):
        '''
        Create a polar contour of variable *var*.  Plot will be either drawn
        on a new matplotlib figure and axes, or you can specify a plot target
        using the *target* kwarg.

        The plot behavior is set by kwargs **dofill** and **dolines**.
        If **dofill** is true, filled contours will be added only (the
        default behavior).
        If **dolines** and **dofill** are both true, accent lines will be added
        on top of the filled contours.
        If **dofill** is false, colored, unfilled contours will be added with
        no accent lines.
        If only **dolines** is true, only accent lines are added.

        Parameters
        ==========
        var : str
           The name of the variable to plot.

        Returns
        =======
        fig : matplotlib figure object
        ax  : matplotlib axes object
        cnt : matplotlib contour object
        cb  : matplotlib colorbar object

        Other Parameters
        ================
        target : Figure or Axes
            If None (default), a new figure is generated from scratch.
            If a matplotlib Figure object, a new axis is created
            to fill that figure.
            If a matplotlib Axes object, the plot is placed
            into that axis.
        loc : int
            Use to specify the subplot placement of the axis
            (e.g. loc=212, etc.) Used if target is a Figure or None.
            Default 111 (single plot).
        n : int
            Set number of levels.  Default is 50.  If unfilled lines are
            added (see *dolines* kwarg), multiples of three provide coherence
            between filled and unfilled contours.
        dofill : bool, defaults to true
            Use filled contours. If false, add unfilled colored contours.
        dolines : bool, defaults to False
            Add unfilled monotone contours to plot, either as a stand-alone
            feature (e.g., if `dofill` is **False**) or to accentuate filled
            contours. Default is **False**.
        maxz : real
            Set the max/min value for the color bar.  Default is set by data.
        max_colat : real
            Set the co-latitude range of the plot, in degrees.  Defaults to 40.
        cmap : str
            Set the colormap.  Default is to use Matplotlib's "Reds" for data
            that is strictly positive and "Seismic" for diverging data.
            Alternatively, legacy Ridley Ionosphere Model color maps can be
            loaded using "l_wr" (white red) or "l_bwr" (blue-white-red),
            where the "l\\_" prefix indicates legacy and not Matplotlib color
            maps.
        add_cbar : bool
            Add colorbar to plot.  Default is **False** which will
            not add one to the plot.
        label : str or None
            Label to place at top of plot.  Defaults to variable name.
        xticksize : int
            Size of longitude markers in text points.  Defaults to 12.
        yticksize : int
            Size of latitude markers in text points.  Defaults to 12.
        lw : float, defaults to 1.
            Set width of lines for any unfilled contours.
        lc : Matplotlib color, defaults to 'k'
            Set color for monochrome line accents.

        Extra keywords are passed to the tricontour(f) routine.

        '''
        # Get only what we need to decrease runtime.
        from math import pi
        from numpy import linspace
        from matplotlib.colors import Normalize
        from matplotlib.ticker import MaxNLocator, MultipleLocator
        from matplotlib.pyplot import colorbar

        fig, ax = set_target(target, polar=True, loc=loc)

        hemi = varname[:2]

        # user defined variables may not have hemisphere marking.
        # Assume nothern hemi in those cases.
        if hemi != 'n_' and hemi != 's_':
            hemi = 'n_'

        # Set ticks for polar axes.
        if label is None:
            label = tex_label(varname)
        lt_labels = ['06', label, '18', '00']
        xticks = [0, pi/2, pi, 3*pi/2]
        lct = MultipleLocator(10)
        minz = self[varname].min()
        if minz < 0.0:
            if not maxz:
                maxz = max([abs(minz), self[varname].max()])
            crange = Normalize(vmin=-1.*maxz, vmax=maxz)
            levs = linspace(-1.*maxz, maxz, n)
        else:
            if not maxz:
                maxz = self[varname].max()
            crange = Normalize(vmin=0., vmax=maxz)
            levs = linspace(0., maxz, n)

        # Get color map if not given:
        if not cmap:
            if self[varname].min() >= 0.0:
                cmap = 'Reds'
            else:
                cmap = 'seismic'
        # Search for legacy maps:
        elif 'l_' in cmap:
            cmap = get_iono_cb(cmap[2:])

        # Set the latitude based on hemisphere:
        theta = self[hemi+'theta']
        if 's_' in hemi:
            theta = 180-self[hemi+'theta']

        # Create contour:
        if dofill:
            # Plot filled contours.
            cnt1 = ax.contourf(self[hemi+'psi']*pi/180.0+pi/2., theta,
                               np.array(self[varname]), levs, norm=crange,
                               cmap=cmap, **kwargs)
        elif not dolines:
            # Plot unfilled contours WITHOUT monochrome lines.
            cnt2 = ax.contour(self[hemi+'psi']*pi/180.0+pi/2., theta,
                              np.array(self[varname]), levs, norm=crange,
                              cmap=cmap, linewidths=lw, **kwargs)

        if dolines:
            # Add monochrome lines.
            cnt2 = ax.contour(self[hemi+'psi']*pi/180.0+pi/2., theta,
                              np.array(self[varname]), n//3, colors=lc,
                              linewidths=lw)
            # clabel(cnt2,fmt='%3i',fontsize=10)

        # Set contour object to return to caller:
        contour = cnt1 if dofill else cnt2

        # Set xtick label size, increase font of top label.
        labels = ax.get_xticklabels()
        for lab in labels:
            lab.set_size(xticksize)
        labels[1].set_size(xticksize*1.25)

        if add_cbar:
            cbarticks = MaxNLocator(7)
            cbar = colorbar(contour, ticks=cbarticks, shrink=0.75,
                            pad=0.08, ax=ax)
            cbar.set_label(tex_label(self[varname].attrs['units']))
        else:
            cbar = False
        ax.set_xticks(xticks)
        ax.set_xticklabels(lt_labels)
        ax.yaxis.set_major_locator(lct)
        ax.set_ylim([0, max_colat])

        # Use text function to manually add pretty ticks.
        ax.set_yticklabels('')  # old ticks off.
        opts = {'size': yticksize, 'rotation': -45,
                'ha': 'center', 'va': 'center'}
        for theta in [80., 70., 60.]:
            txt = '{:02.0f}'.format(theta)+r'$^{\circ}$'
            ax.text(pi/4., 90.-theta, txt, color='w', weight='heavy', **opts)
            ax.text(pi/4., 90.-theta, txt, color='k', weight='light', **opts)

        return fig, ax, contour, cbar

    def add_cont(self, *args, **kwargs):
        '''For reverse compatability only.'''
        return self.add_contour(*args, **kwargs)

    def add_contour_geo(self, varname, n=50, target=None, loc=111,
                        add_cbar=False, cmap='Greens', lc='k', lw=1.,
                        dofill=True, dolines=False, show_night=True,
                        vmin=None, vmax=None, **kwargs):
        '''
        Create a contour of variable *varname* using Cartopy and geographic
        coordinates.

        The plot behavior is set by kwargs **dofill** and **dolines**.
        If **dofill** is true, filled contours will be added only (the
        default behavior).
        If **dolines** and **dofill** are both true, accent lines will be added
        on top of the filled contours.
        If **dofill** is false, colored, unfilled contours will be added with
        no accent lines.
        If only **dolines** is true, only accent lines are added.

        Parameters
        ==========
        var : str
           The name of the variable to plot.

        Returns
        =======
        fig : matplotlib figure object
        ax  : matplotlib axes object
        cnt : matplotlib contour object
        cb  : matplotlib colorbar object

        Other Parameters
        ================
        target : Figure or Axes
            If None (default), a new figure is generated from scratch.
            If a matplotlib Figure object, a new axis is created
            to fill that figure.
            If a matplotlib Axes object, the plot is placed
            into that axis.
        loc : int
            Use to specify the subplot placement of the axis
            (e.g. loc=212, etc.) Used if target is a Figure or None.
            Default 111 (single plot).
        n : int
            Set number of levels.  Default is 50.  If unfilled lines are
            added (see *dolines* kwarg), multiples of three provide coherence
            between filled and unfilled contours.
        dofill : bool, defaults to true
            Use filled contours. If false, add unfilled colored contours.
        dolines : bool, defaults to False
            Add unfilled monotone contours to plot, either as a stand-alone
            feature (e.g., if `dofill` is **False**) or to accentuate filled
            contours. Default is **False**.
        vmin, vmax : real
            Set the max/min value for the color bar.  Default is set by data.
        cmap : str
            Set the colormap for filled contours. Default is **Greens**.
        add_cbar : bool
            Add colorbar to plot.  Default is **False** which will
            not add one to the plot.
        label : str or None
            Label to place at top of plot.  Defaults to variable name.
        xticksize : int
            Size of longitude markers in text points.  Defaults to 12.
        yticksize : int
            Size of latitude markers in text points.  Defaults to 12.
        lw : float, defaults to 1.
            Set width of lines for any unfilled contours.
        lc : Matplotlib color, defaults to 'k'
            Set color for monochrome line accents.

        Extra keywords are passed to the tricontour(f) routine.

        '''

        import cartopy.crs as ccrs
        from cartopy.feature.nightshade import Nightshade
        from matplotlib.colors import Normalize

        # Get geographic lat/lon and time for convenience.
        tnow = self.attrs['time']
        self.calc_geo_coords()
        glat, glon = self['n_glat'], self['n_glon']

        # get the solar position. this allows us to orient noon on top
        # slon, slat = solar_position(tnow)

        # Set color range:
        zmin, zmax = self[varname].min(), self[varname].max()
        absmax = max(zmax, np.abs(zmin))
        if vmin is None:
            vmin = -absmax if zmin < 0 else 0
        if vmax is None:
            vmax = absmax
        crange = Normalize(vmin=vmin, vmax=vmax)
        levs = np.linspace(vmin, vmax, n)

        # Create figure using set_target syntax:
        fig, ax = set_target(target, figsize=(8, 8), loc=loc,
                             projection=ccrs.Orthographic(180, 90))
        # note: projection=ccrs.Orthographic(slon + 180, 90))

        if dofill:
            # Plot filled contours.
            cont = ax.scatter(glon, glat, c=self[varname], vmin=vmin,
                              vmax=vmax, transform=ccrs.PlateCarree(),
                              cmap=cmap, **kwargs)
            # cont = ax.tricontourf(glon.flatten(), glat.flatten(),
            #                       self[varname].flatten(), levs, norm=crange,
            #                       cmap=cmap, transform=ccrs.PlateCarree(),
            #                       **kwargs)
        elif not dolines:
            # Plot unfilled contours WITHOUT monochrome lines.
            cnt2 = ax.tricontour(glon.flatten(), glat.flatten(),
                                 self[varname].flatten(), levs, norm=crange,
                                 linewidths=lw, cmap=cmap,
                                 transform=ccrs.PlateCarree(), **kwargs)

        if dolines:
            # Add monochrome lines.
            cnt2 = ax.tricontour(glon.flatten(), glat.flatten(),
                                 self[varname].flatten(), n//3,
                                 colors=lc, linewidths=lw,
                                 transform=ccrs.PlateCarree(), )

        # Set contour object to return to caller:
        contour = cont if dofill else cnt2

        if add_cbar:
            cbar = plt.colorbar(contour, shrink=0.75, pad=0.08, ax=ax)
            cbar.set_label(tex_label(self[varname].attrs['units']))
        else:
            cbar = False

        # North pole:
        # ax.plot(0, 90, 'ro', transform=ccrs.PlateCarree())
        if show_night:
            ax.add_feature(Nightshade(tnow, alpha=0.2))
        ax.coastlines()
        ax.set_global()

        return fig, ax, contour, cbar

    def create_asi(self, glon, glat, **kwargs):
        '''
        Create and return an All-Sky Imager (ASI) extraction.

        See `spacepy.pybats.rim.AllSky` for additional kwargs.

        Parameters
        ==========
        lon, lat : float
            The geographic latitude and longitude of the ASI.

        '''

        return AllSky(self, glon, glat, **kwargs)

    def create_keostripe(self, varname, glon, glat, dlat=4.455, npix=1024):
        '''
        Generate a keogram stripe (geographic south-to-north extraction)
        about a target geographic latitude/longitude for variable *varname*.

        glon, glat : float
            Geographic longitude and latitude of virtual allsky, in degrees.

        dlat : float, defaults to 4.455
            Half-angle view cone in degrees.

        npix : int, defaults to 1024
            The number of points ("pixels") to extract.
        '''

        from matplotlib.tri import Triangulation, LinearTriInterpolator

        # Create coordinates for keogram slice.
        lats = np.linspace(glat-dlat, glat+dlat, npix)
        lons = np.zeros(lats.size) + glon

        # Wrap over pole as necessary:
        mask = lats > 90
        lats[mask] = 180 - lats[mask]
        lons[mask] += 180

        # Set up interpolator:
        self.calc_geo_coords()
        triang = Triangulation(self['n_glon'].flatten(),
                               self['n_glat'].flatten())
        triinterp = LinearTriInterpolator(triang, self[varname].flatten())

        # Interpolate and return:
        return lons, lats, triinterp(lons, lats)


class AllSky(PbData):
    '''
    A class for generating and handling virtual All-Sky imagers (ASIs)
    generated from an IE 2D output cut.

    The ASI data is arranged primarily in a local coordinate system:
    *eta* is the polar angle from local zenith (i.e., 0 is straight up,
          90 is tangent to the horizontal).
    *alpha* is the azimuthal angle from local north (i.e., 180 is
            geographic south).

    Example usage:

    The easiest way to generate a virtual all-sky image is from the
    `generate_asi()` method of the `pybats.rim.Iono` class:

    >>> from spacepy.pybats import rim
    >>> iono = rim.Iono('it020511_170640_000.idl.gz')
    >>> asi = rim.gen_asi(15.83, 78.2)

    Parameters
    ==========
    lon, lat : float
        The geographic latitude and longitude of the ASI.
    iono : `spacepy.pybats.rim.Iono`
        The underlying RIM dataset from which to create the image.
    fov : float, defaults to 4.455
        The half-angle field-of-view of the overhead aurora. Default values
        correspond to typical ASI capabilities.
    deta, dalpha : float, .1 and 2, respectively
        The "resolution" of the camera in the polar and azimuthal directions,
        respectively. Values are given in degrees.

    '''

    def __init__(self, iono, lon, lat, deta=.1, dalpha=2, fov=4.455,
                 *args, **kwargs):

        from matplotlib import tri

        super(AllSky, self).__init__(*args, **kwargs)

        # Cartopy & associates work better if West longitude is negative:
        if lon > 180:
            lon -= 360

        # Save the file name that created the object.
        self.attrs['file'] = iono.attrs['file']
        self.attrs['glon'] = lon
        self.attrs['glat'] = lat

        # Get hemisphere prefix:
        hemi = 'n_' if lat > 0 else 's_'

        # Create field-of-view in geographic coordinates:
        etas, alphas = np.meshgrid(np.arange(0, fov, deta),
                                   np.arange(0, 360., dalpha))

        # Now turn that into a set of lat-lon values
        dlats = etas * np.sin(np.deg2rad(alphas))
        dlons = etas * np.cos(np.deg2rad(alphas))

        # Rotate to standard polar coordinates:
        lats = lat + dlats
        lons = lon + dlons / np.sin(np.deg2rad(90. - lats))

        # Stash grid information to object:
        self['glon'] = dmarray(lons, {'units': 'degrees'})
        self['glat'] = dmarray(lats, {'units': 'degrees'})
        self['eta'] = dmarray(etas, {'units': 'degrees'})
        self['alpha'] = dmarray(alphas, {'units': 'degrees'})

        # Prepare Iono object by calculating geographic coordinates:
        iono.calc_geo_coords()
        # Create triangulation object:
        triang = tri.Triangulation(iono['n_glon'].flatten(),
                                   iono['n_glat'].flatten())

        for x in iono.namevar:
            interp = tri.LinearTriInterpolator(triang, iono[hemi+x].flatten())
            self[x] = dmarray(interp(lons, lats),
                              {'units': iono[hemi+x].attrs['units']})

    def extract_keo(self, var):
        '''
        Extract and return a 1D keogram (south-to-north slice) of variable
        *var*.
        '''

        pass

    def add_fov(self, target,  label=None, lsize=14, ellipse_kwargs={}):
        '''
        Add an ellipse to an existing field-of-view to a matplotlib Axes object
        that is using Cartopy's PlateCarree projection (`target`) that
        represents the AllSky object's field-of-view.

        Parameters
        ----------
        target : Matplotlib Axes object
            The axes object onto which the POV will be added.
        lon, lat : float
            The center of the POV eclipse, in degrees.
        dlon, dlat : float
            The lat/lon widths of the POV oval, in degrees.
        label : string, defaults to None
            Create label at circle center.
        lsize : float, defaults to 14
            Label font size in points.
        ellipse_kwargs : dict
            Dictionary of kwargs to send to the MPL ellipse patch.
            Note that kwarg 'fill' is always set to False.
        '''

        from matplotlib.patches import Ellipse
        import cartopy.crs as ccrs

        # Get lat/lon of ASI station:
        lon, lat = self.attrs['glon'], self.attrs['glat']

        # Set defaults in ellipse kwargs:
        if 'ec' not in ellipse_kwargs:
            ellipse_kwargs['ec'] = 'crimson'
        if 'lw' not in ellipse_kwargs:
            ellipse_kwargs['lw'] = 2.0
        ellipse_kwargs['fill'] = False

        dlon, dlat = calc_fov(lat)

        pov = Ellipse((lon, lat), 2*dlon, 2*dlat, transform=ccrs.PlateCarree(),
                      **ellipse_kwargs)
        target.add_patch(pov)

        # Add label to center:
        if label is not None:
            target.text(lon, lat, label, size=lsize,
                        transform=ccrs.PlateCarree(), ha='center', va='center')

    def add_view(self, var, target=None, n=50, vmin=False, vmax=False,
                 cmap='Greys_r', add_cbar=False, label=None, loc=111,
                 xticksize=12, yticksize=12, **kwargs):
        '''
        Create an ASI POV of variable *var*.

        Parameters
        ==========
        var : str
           The name of the variable to plot.

        Returns
        =======
        fig : matplotlib figure object
        ax  : matplotlib axes object
        cnt : matplotlib contour object
        cb  : matplotlib colorbar object

        Other Parameters
        ================
        target : Figure or Axes
            If None (default), a new figure is generated from scratch.
            If a matplotlib Figure object, a new axis is created
            to fill that figure.
            If a matplotlib Axes object, the plot is placed
            into that axis.
        loc : int
            Use to specify the subplot placement of the axis
            (e.g. loc=212, etc.) Used if target is a Figure or None.
            Default 111 (single plot).
        n : int
            Set number of levels.  Default is 50.  If unfilled lines are
            added (see *dolines* kwarg), multiples of three provide coherence
            between filled and unfilled contours.
        vmin, vmax : real
            Set the max/min value for the color bar.  Default is set by data.
        cmap : str
            Set the colormap.  Default is Matplotlib's
        add_cbar : bool
            Add colorbar to plot.  Default is **False** which will
            not add one to the plot.
        label : str or None
            Label to place at top of plot.  Defaults to variable name.
        xticksize : int
            Size of longitude markers in text points.  Defaults to 12.
        yticksize : int
            Size of latitude markers in text points.  Defaults to 12.

        Extra keywords are passed to the pcolor routine.
        '''

        if vmin is False:
            vmin = self[var].min()
        if vmax is False:
            vmax = self[var].max()

        fig, ax = set_target(target, polar=True, loc=loc)
        cnt1 = ax.pcolor(np.deg2rad(self['alpha']),
                         self['eta'], np.array(self[var]),
                         vmin=vmin, vmax=vmax, cmap=cmap, **kwargs)

        if add_cbar:
            cbar = plt.colorbar(cnt1, shrink=0.75, pad=0.08, ax=ax)
            cbar.set_label(tex_label(self[var].attrs['units']))
        else:
            cbar = False

        return fig, ax, cnt1, cbar


class OvalDebugFile(PbData):
    '''
    The auroral oval calculations in RIM may spit out special debug files that
    are extremely useful.  This class handles reading and plotting the data
    contained within those files.
    '''

    def __init__(self, infile, *args, **kwargs):
        super(OvalDebugFile, self).__init__(*args, **kwargs)
        self.attrs['file'] = infile
        self._readascii()

    def _readascii(self):
        '''
        Loads data & populates object upon instantiation.
        '''

        import datetime as dt

        # Slurp in lines:
        f = open(self.attrs['file'])
        lines = f.readlines()
        f.close()

        # Parse header to get longitude in radians:
        line = lines.pop(0)
        self['lon'] = np.array(line.split('=')[-1].split(), dtype=float) \
            * np.pi/180.
        line = lines.pop(0)

        # Some helper vars:
        nLons = self['lon'].size
        nLine = len(lines)

        # Create container arrays:
        self['time'] = np.zeros(nLine, dtype=object)
        self['oval'] = np.zeros((nLine, nLons))

        # Parse rest of file:
        for j, l in enumerate(lines):
            self['time'][j] = dt.datetime.strptime(l[:19], '%Y %m %d %H %M %S')
            self['oval'][j, :] = l.split()[7:]

    def get_oval(self, time, interp=True):
        '''
        Given a datetime, *time*, interpolate the oval position to that time.
        If *time* is outside the range of self['time'], an exception will be
        raised.  Linear interpolation is used unless kwarg *interp* is False.
        In that case, the value of the oval nearest to *time* will be used
        without interpolation.

         Parameters
        ==========
        time : datetime.datetime
           The time at which the oval is requested.

        Returns
        =======
        oval : numpy.ndarray
           Oval location at time *time* in radians.  Zero corresponds to local
           noon.

        Other Parameters
        ================
        interp : bool
            Set interpolation behavior.  If **True**, linear interpolation is
            used.  If **False**, the oval location nearest to *time* is used
            without interpolation.

        Examples
        ========
        >>>
        '''

        from matplotlib.dates import date2num

        # If *time* is outside the bounds of self['time'], raise exception
        # to avoid extrapolation.
        if time < self['time'][0] or time > self['time'][-1]:
            raise ValueError('Given time outside object range ' +
                             'and requires extrapolation')

        # Turn datetimes into numbers.
        time = date2num(time)
        ovaltime = date2num(self['time'])

        # Start by obtaining the indices of the time array that bound
        index = np.arange(self['time'].size)
        i1 = index[time >= ovaltime][-1]  # Value before time
        i2 = index[time <= ovaltime][0]  # Value after time

        # Check for exact matches:
        dT1 = np.abs(ovaltime[i1]-time)
        dT2 = np.abs(ovaltime[i2]-time)
        if dT1 == 0:
            return self['oval'][i1]
        if dT2 == 0:
            return self['oval'][i2]

        # If no interpolation, just send back nearest neighbor:
        if not interp:
            if dT1 < dT2:
                return self['oval'][i1]
            else:
                return self['oval'][i2]

        # If interpolation, get slope and y-intercept vectors:
        dT = ovaltime[i2]-ovaltime[i1]
        m = (self['oval'][i2]-self['oval'][i1])/dT
        b = self['oval'][i2] - m*ovaltime[i2]

        # Interpolate and return:
        return m*time + b

    def add_oval_line(self, time, *args, **kwargs):
        '''
        Adds the location of the auroral oval at time *time* as a line plot on
        to *target*, which must be a Matplotlib figure/axes.

        If *target* not given, a new axes object is created.  If *target* is
        not an existing axes object, a new axes object is created and
        customized to be an ionosphere polar plot.

        Extra arguments/kwargs are sent to :func:`~matplotlib.pyplot.plot`.

        Parameters
        ==========
        time : integer or datetime
           Sets the time at which to plot the line.  If an integer is used,
           the integer is used to index the internal array naively.  If a
           datetime object is given and is within the bounds of self['time'],
           the oval location will be interpolated to *time*.  Control of the
           interpolation happens via the *interp* keyword.

        Returns
        =======
        fig  : matplotlib figure object
        ax   : matplotlib axes object
        line : matplotlib line object

        Other Parameters
        ================
        target : Figure or Axes
            If None (default), a new figure is generated from scratch.
            If a matplotlib Figure object, a new axis is created
            to fill that figure.
            If a matplotlib Axes object, the plot is placed
            into that axis.
        loc : int
            Use to specify the subplot placement of the axis
            (e.g. loc=212, etc.) Used if target is a Figure or None.
            Default 111 (single plot).
        interp : bool
            Control the behavior of time interpolation when the *time* argument
            is given as a datetime object.  Defaults to **True**, meaning that
            oval location is interpolated in time.

        Examples
        ========
        >>>
        '''

        import datetime as dt

        # Handle kwargs not being handed to plot:
        target = None
        loc = 111
        interp = True
        if 'target' in kwargs:
            target = kwargs.pop('target')
        if 'interp' in kwargs:
            interp = kwargs.pop('interp')
        if 'loc' in kwargs:
            loc = kwargs.pop('loc')

        # Set plot targets:
        fig, ax = set_target(target, polar=True, loc=loc)

        # Get oval interpolated in time:
        if type(time) is dt.datetime:
            oval = self.get_oval(time, interp=interp)
        elif type(time) is int:
            oval = self['oval'][time]
        else:
            raise TypeError('Unrecognized type for *time*:'+type(time))

        # Plot oval:
        line = ax.plot(self['lon']+np.pi/2., oval, *args, **kwargs)

        return fig, ax, line
