#!/opt/bin/python3

"""
This reads an image file created by a gEAR plotting function and prints it as a binary
stream, suitable for serving as an img['src'] from an html page.
"""

import cgi
import json
import os
import re
import sys

lib_path = os.path.abspath(os.path.join('..', '..', 'lib'))
sys.path.append(lib_path)
import geardb
from gear.analysis import get_analysis
from gear.colorblind import is_enabled, variant_name


def main():
    form = cgi.FieldStorage()
    analysis_id = form.getfirst('analysis_id')
    analysis_type = form.getfirst('analysis_type')
    dataset_id = form.getfirst('dataset_id')
    session_id = form.getfirst('session_id')
    colorblind_mode = is_enabled(form.getfirst('colorblind_mode', ''))
    result = {"success": 0}

    ds = geardb.get_dataset_by_id(dataset_id)
    if not ds:
        print("No dataset found with that ID.", file=sys.stderr)
        result['success'] = 0
        print('Content-Type: application/json\n\n')
        print(json.dumps(result))
        return
    is_spatial = ds.dtype == "spatial"

    analysis_obj = None
    if analysis_id or analysis_type:
        analysis_obj = {
            'id': analysis_id if analysis_id else None,
            'type': analysis_type if analysis_type else None,
        }

    try:
        ana = get_analysis(analysis_obj, dataset_id, session_id, is_spatial=is_spatial)
    except Exception:
        print("Analysis for this dataset is unavailable.", file=sys.stderr)
        result['success'] = 0
        print('Content-Type: application/json\n\n')
        print(json.dumps(result))
        return

    ## if the analysis is primary images are getting saved as user_unsaved
    if ana.type == 'primary':
        ana.type = 'user_unsaved'

    # this has to be what the scanpy library calls it, since we don't seem to be able to
    #  control it: scanpy GitHub ticket #73
    analysis_name = form.getfirst('analysis_name')

    data_file_path = ana.dataset_path
    ana_directory = os.path.normpath(os.path.dirname(data_file_path))
    image_path = "{0}/figures/{1}.png".format(ana_directory, analysis_name)
    #print("DEBUG: streaming image at path: {0}".format(image_path), file=sys.stderr)

    # Normalize path to avoid directory traversal attacks (e.g. ../../../etc/passwd) and validate
    image_path = os.path.normpath(image_path)
    if not image_path.startswith(ana_directory):
        raise Exception("Invalid filename: {}".format(image_path))

    # Colorblind viewers get the step's colorblind copy when one was made (only some steps make one)
    if colorblind_mode:
        colorblind_path = os.path.normpath(
            "{0}/figures/{1}.png".format(ana_directory, variant_name(analysis_name)))
        if colorblind_path.startswith(ana_directory) and os.path.exists(colorblind_path):
            image_path = colorblind_path

    # Name the download for its plot and analysis (e.g. pca_<analysis id>.png); without this,
    #  browsers save every workbench image as get_analysis_image.png
    plot_name = os.path.splitext(os.path.basename(image_path))[0]
    download_name = re.sub(r"[^A-Za-z0-9._-]", "_", "{0}_{1}.png".format(plot_name, ana.id or dataset_id))

    try:
        with open(image_path, 'rb') as f:
            print("Content-Type: image/png")
            print('Content-Disposition: inline; filename="{0}"\n'.format(download_name))
            sys.stdout.flush() # <---
            sys.stdout.buffer.write(f.read())
    except FileNotFoundError as e:
        print(str(e), file=sys.stderr)
        # ensure a 404 response
        print("Status: 404 Not Found\n")
        print("Content-Type: text/plain\n")
        print("File not found: {0}".format(image_path))
        print("Error: {0}".format(e))

if __name__ == '__main__':
    main()
