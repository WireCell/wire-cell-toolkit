#!/usr/bin/env python
'''
Locate edep-sim (and the Geant4 and ROOT it needs) for the WireCellEdep package.

edep-sim is an optional, auto-discovered dependency:

    (no option)              use edep-sim if a new enough one is found
    --with-edepsim=no        never use it (the 'edep' package is not built)
    --with-edepsim=yes       require it; configure fails if not found
    --with-edepsim=<prefix>  require it, from that install prefix

--with-edepsim-include and --with-edepsim-lib override <prefix>/include/EDepSim
and <prefix>/lib (and also make edep-sim required).

The thread-affine TrackingService that WireCellEdep uses first appears in
edep-sim 4.5.0, so older releases are treated as not found.  edep-sim ships no
pkg-config file and no version header; its version is read from the installed
<prefix>/lib/cmake/EDepSim/EDepSimConfigVersion.cmake.

Without a prefix, edep-sim is searched for under $EDEPSIM_ROOT, $EDEPSIM_DIR,
$CMAKE_PREFIX_PATH and the prefix of an "edep-sim" program found in $PATH.
Geant4 is located with geant4-config and ROOT with root-config (found in PATH
or under --with-root).  On success this sets the EDEPSIM uselib and HAVE_EDEPSIM.
'''

import os
import re
import os.path as osp
from waflib.Configure import conf
from waflib.Logs import debug, info

import generic

MIN_VERSION = (4, 5, 0)
LIBS = ['edepsim_service', 'edepsim', 'edepsim_io']


def options(opt):
    opt = opt.add_option_group('edep-sim Options')
    opt.add_option('--with-edepsim', type=str, default=None,
                   help="edep-sim (>= %s) install location, yes to require "
                   "or no to disable (default: use if found)"
                   % '.'.join(map(str, MIN_VERSION)))
    opt.add_option('--with-edepsim-include', type=str, default=None,
                   help="give edep-sim include directory (default <prefix>/include/EDepSim)")
    opt.add_option('--with-edepsim-lib', type=str, default=None,
                   help="give edep-sim library directory (default <prefix>/lib)")


def _parse_version(text):
    return tuple(int(v) for v in re.findall(r'\d+', text)[:3])


def _cmake_version(prefix):
    '''
    Return (version tuple, version string) from an edep-sim install prefix, or
    None if the prefix holds no edep-sim CMake package.
    '''
    for libdir in ('lib', 'lib64'):
        fname = osp.join(prefix, libdir, 'cmake', 'EDepSim', 'EDepSimConfigVersion.cmake')
        if not osp.exists(fname):
            continue
        m = re.search(r'set\s*\(\s*PACKAGE_VERSION\s+"([^"]+)"', open(fname).read())
        if m:
            return _parse_version(m.group(1)), m.group(1)
    return None


def _candidate_prefixes(cfg):
    'Install prefixes where an undirected search looks for edep-sim.'
    cands = list()
    for var in ('EDEPSIM_ROOT', 'EDEPSIM_DIR'):
        val = os.environ.get(var)
        if val:
            cands.append(val)
    cands += [p for p in os.environ.get('CMAKE_PREFIX_PATH', '').split(':') if p]
    exe = cfg.find_program('edep-sim', var='EDEPSIM_EXE', mandatory=False)
    if exe:
        cands.append(osp.dirname(osp.dirname(osp.realpath(exe[0]))))
    seen = list()
    for c in cands:
        c = osp.realpath(c)
        if c not in seen:
            seen.append(c)
    return seen


@conf
def check_edepsim(cfg):
    want = generic.with_p(cfg.options, 'edepsim')
    if want is False:
        info("edep-sim: disabled by --with-edepsim")
        return
    required = want is not None   # yes, a path, or -include/-lib given
    minstr = '.'.join(map(str, MIN_VERSION))

    def fail_or_skip(why):
        if required:
            cfg.fatal("edep-sim was requested (--with-edepsim) but %s" % why)
        info("edep-sim: not using it: %s" % why)

    instdir = cfg.options.with_edepsim
    if instdir and generic.boolish(instdir) is not True:
        prefixes = [instdir]
    else:
        prefixes = _candidate_prefixes(cfg)

    cfg.start_msg('Checking for edep-sim >= %s' % minstr)
    prefix = version = None
    too_old = list()
    for pre in prefixes:
        got = _cmake_version(pre)
        if got is None:
            continue
        if got[0] >= MIN_VERSION:
            prefix, version = pre, got[1]
            break
        too_old.append('%s (%s)' % (got[1], pre))
    if prefix is None:
        cfg.end_msg('not found' + (': too old: ' + ', '.join(too_old) if too_old else ''),
                    color='YELLOW')
        return fail_or_skip('no edep-sim >= %s was found' % minstr)
    cfg.end_msg('%s in %s' % (version, prefix))

    incdir = cfg.options.with_edepsim_include or osp.join(prefix, 'include', 'EDepSim')
    libdir = cfg.options.with_edepsim_lib or osp.join(prefix, 'lib')
    cfg.env.INCLUDES_EDEPSIM = incdir.split(',')
    cfg.env.LIBPATH_EDEPSIM = libdir.split(',')

    # Geant4 and ROOT flags, accumulated into the same EDEPSIM uselib.
    g4cfg = cfg.find_program('geant4-config', var='GEANT4_CONFIG', mandatory=False)
    if not g4cfg:
        return fail_or_skip('geant4-config (needed by edep-sim) was not found')
    cfg.check_cfg(path=g4cfg, package='', args='--cflags --libs',
                  uselib_store='EDEPSIM', mandatory=required)

    rpath = list()
    for topdir in (getattr(cfg.options, 'with_root', None), os.getenv('ROOTSYS', None)):
        if topdir and generic.boolish(topdir) not in (True, False):
            rpath.append(osp.join(topdir, 'bin'))
    rootcfg = cfg.find_program('root-config', var='EDEPSIM_ROOT_CONFIG',
                               path_list=rpath or None, mandatory=False)
    if not rootcfg:
        return fail_or_skip('root-config (needed by edep-sim) was not found')
    cfg.check_cfg(path=rootcfg, package='', args='--cflags --libs',
                  uselib_store='EDEPSIM', mandatory=required)

    # Header and libraries that only exist from 4.5.0 (the tracking service).
    ok = cfg.check_cxx(header_name='EDepSimTrackingService.hh', lib=LIBS,
                       use='EDEPSIM', uselib_store='EDEPSIM',
                       define_name='HAVE_EDEPSIM_LIB',
                       msg='Checking for the edep-sim tracking service',
                       mandatory=required)
    if not ok:
        return fail_or_skip('the edep-sim tracking service failed to compile/link')
    cfg.env.HAVE_EDEPSIM = 1
    debug('edepsim: HAVE EDEPSIM %s at %s' % (version, prefix))


def configure(cfg):
    cfg.check_edepsim()
