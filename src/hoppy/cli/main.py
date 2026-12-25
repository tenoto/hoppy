import argparse
import sys
from hoppy import __version__
from hoppy.config.paths import archive_root
from hoppy.missions.xrism.archive import download


def main(argv=None):
    parser = argparse.ArgumentParser(description='HOPPY: traceable X-ray data acquisition')
    parser.add_argument('--version', action='version', version=__version__)
    missions = parser.add_subparsers(dest='mission', required=True)
    xrism = missions.add_parser('xrism')
    commands = xrism.add_subparsers(dest='command', required=True)
    get = commands.add_parser('download', help='Download public XRISM data from HEASARC S3')
    get.add_argument('--obsid', required=True)
    get.add_argument('--scope', choices=['resolve', 'all'], default='resolve')
    get.add_argument('--project-root', help='Project containing config.yaml, archive, process, analysis')
    get.add_argument('--archive-root')
    get.add_argument('--paths-config')
    get.add_argument('--dry-run', action='store_true', help='List remote files without writing local files')
    get.add_argument('--timeout', type=float, default=60)
    get.add_argument('--retries', type=int, default=3)
    rep = commands.add_parser('reprocess', help='Resolve recalibration and standard screening')
    rep.add_argument('--obsid', required=True)
    rep.add_argument('--project-root', required=True)
    rep.add_argument('--settings')
    rep.add_argument('--run-id')
    mode = rep.add_mutually_exclusive_group()
    mode.add_argument('--execute', action='store_true')
    mode.add_argument('--dry-run', action='store_true')
    for name,help_text in [('resolve','Resolve observation workflow (01–07)'),
                           ('xtend','Xtend observation workflow (30–36)')]:
        flow = commands.add_parser(name, help=help_text)
        flow.add_argument('--project-root', required=True)
        flow.add_argument('--config', required=True)
        flow.add_argument('--step', required=True)
        flow_mode = flow.add_mutually_exclusive_group()
        flow_mode.add_argument('--execute', action='store_true')
        flow_mode.add_argument('--dry-run', action='store_true')
    args = parser.parse_args(argv)
    try:
        if args.command in ('resolve','xtend'):
            from hoppy.missions.xrism import pipeline, xtend_pipeline
            runner = pipeline if args.command == 'resolve' else xtend_pipeline
            options = ['--project-root',args.project_root,'--config',args.config,
                       '--step',args.step,'--execute' if args.execute else '--dry-run']
            return runner.main(options)
        if args.command == 'reprocess':
            from hoppy.missions.xrism.reprocess import reprocess
            reprocess(args.project_root, args.obsid, args.settings, args.execute, args.run_id)
            return 0
        if args.project_root:
            if args.archive_root or args.paths_config:
                raise ValueError('--project-root cannot be combined with --archive-root or --paths-config')
            from hoppy.config.project import project_archive
            root = project_archive(args.project_root)
        else:
            root = archive_root(args.archive_root, args.paths_config)
        download(args.obsid, root, args.scope,
                 args.dry_run, args.timeout, args.retries)
        return 0
    except KeyboardInterrupt:
        print('Interrupted. Download can resume; reprocess must use a new run ID.', file=sys.stderr)
        return 130
    except Exception as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        return 1
