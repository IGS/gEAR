"""
available_display_types.py - Determine which plot types can be drawn for a dataset.

Serves /h5ad/<dataset_id>/availableDisplayTypes (single-gene) and
/h5ad/<dataset_id>/mg_availableDisplayTypes (multigene) in www/api/api.py.
"""

import os

import geardb
from flask import request
from flask_restful import Resource

from .common import (
    DATASET_LOAD_ERROR,
    get_adata_shadow,
    get_spatial_adata,
    log_exception,
)


def tsne_or_umap_present(ana):
  """Return True if tSNE or UMAP plot was calculated for the given analysis."""
  return ana.tsne['tsne_calculated'] == 1 or ana.tsne['umap_calculated'] == 1


class MGAvailableDisplayTypes(Resource):
    """Resource for retrieving available multigene display types from given dataset id

    Parameters
    ----------
    dataset_id: str
      Dataset ID
    session_id: str
      Session ID
    analysis_id: str
      Analysis ID

    Returns
    -------
    dict
        Available display types

    """

    def post(self, dataset_id):
        """
        Return a dict of multigene display type names mapped to availability booleans.

        Request body keys: dataset_id, session_id, analysis_id. Availability depends on
        the number of categorical and numeric obs columns and the embeddings in obsm.
        """
        req = request.get_json()
        dataset_id = req.get('dataset_id')
        session_id = req.get('session_id')
        analysis_id = req.get('analysis_id')

        dotplot = True
        heatmap = True
        mg_violin = True
        volcano = True
        quadrant = True
        mg_tsne_static = False
        mg_umap_static = False
        mg_pca_static = False

        ds = geardb.get_dataset_by_id(dataset_id)
        if not ds:
            return {
                "success": -1,
                'message': "No dataset found with that ID"
            }

        try:
          if ds.dtype == "spatial":
              adata = get_spatial_adata(analysis_id, dataset_id, session_id)
          else:
              adata = get_adata_shadow(analysis_id, dataset_id, session_id)
        except FileNotFoundError:
            return {
                "success": -1,
                'message': "No dataset file found."
            }
        except Exception:
            log_exception(f"Could not load dataset {ds.id} for its available display types:")
            return {
                "success": -1,
                'message': DATASET_LOAD_ERROR
            }

        columns = adata.obs.columns.tolist()

        if "replicate" in columns:
          columns.remove('replicate')

        columns = [col for col in columns if not col.endswith('_colors')]

        # Filter only categorical columns
        categorical_columns = list(filter(lambda x: adata.obs[x].dtype.name == 'category', columns))

        # If there are no categorical columns, then we can't draw any plots so return error
        if len(categorical_columns) == 0:
          return {
            "success": -1,
            'message': "No categorical columns found in this dataset, so plots cannot be drawn. Please choose another dataset."
          }

        # Volcano plots must have at least 2 distinct categorical columns
        if len(categorical_columns) < 2:
          volcano = False

        # Quadrant plots must have at least 3 distinct categorical columns
        if len(categorical_columns) < 3:
          quadrant = False

        if hasattr(adata, 'obsm') and 'X_tsne' in adata.obsm:
            mg_tsne_static = True
        elif hasattr(adata, 'obsm') and 'X_umap' in adata.obsm:
            mg_umap_static = True
        elif hasattr(adata, 'obsm') and 'X_pca' in adata.obsm:
            mg_pca_static = True

        # if at least two columns are float or int, enable tsne/umap/pca plots
        if len([col for col in columns if "float" in str(adata.obs[col].dtype) or "int" in str(adata.obs[col].dtype)]) >= 2:
          mg_tsne_static = True
          mg_umap_static = True
          mg_pca_static = True

        available_display_types = {
          "dotplot": dotplot,
          "heatmap": heatmap,
          "mg_violin": mg_violin,
          "volcano": volcano,
          "quadrant": quadrant,
          "mg_pca_static": mg_pca_static,
          "mg_tsne_static": mg_tsne_static,
          "mg_umap_static": mg_umap_static
        }

        return available_display_types, 200

class AvailableDisplayTypes(Resource):
    """Resource for retrieving available display types from given dataset id

    Parameters
    ----------
    dataset_id: str
      Dataset ID
    session_id: str
      Session ID
    analysis_id: str
      Analysis ID

    Returns
    -------
    dict
        Available display types
    """
    def post(self, dataset_id):
        """
        Return a dict of single-gene display type names mapped to availability booleans.

        Request body keys: dataset_id, session_id, analysis_id. Availability depends on
        obs column types, embeddings in obsm, and whether an uploaded SVG exists.
        """
        req = request.get_json()
        dataset_id = req.get('dataset_id')
        session_id = req.get('session_id')
        analysis_id = req.get('analysis_id')

        line = False
        scatter = True  # Should always have scatter as an option
        scatter3d = False
        tsne_static = False
        umap_static = False
        pca_static = False
        tsne_umap_pca_dynamic = False
        svg_exists = False

        ds = geardb.get_dataset_by_id(dataset_id)
        if not ds:
            return {
                "success": -1,
                'message': "No dataset found with that ID"
            }

        try:
          if ds.dtype == "spatial":
              adata = get_spatial_adata(analysis_id, dataset_id, session_id)
          else:
              adata = get_adata_shadow(analysis_id, dataset_id, session_id)

              # Determine if SVG exists for the primary dataset.
              h5_path = ds.get_file_path()
              (base_path, _) = h5_path.split('/datasets/')
              svg_path = f"{base_path}/datasets_uploaded/{dataset_id}.svg"
              # santize svg_path to prevent path traversal
              base_path = os.path.normpath(base_path)
              full_svg_path = os.path.normpath(svg_path)
              if full_svg_path.startswith(base_path) and os.path.exists(full_svg_path):
                svg_exists = True

        except FileNotFoundError:
            return {
                "success": -1,
                'message': "No dataset file found."
            }
        except Exception:
            log_exception(f"Could not load dataset {ds.id} for its available display types:")
            return {
                "success": -1,
                'message': DATASET_LOAD_ERROR
            }

        if hasattr(adata, 'obsm') and 'X_tsne' in adata.obsm:
            tsne_static = True
            tsne_umap_pca_dynamic = True
        elif hasattr(adata, 'obsm') and 'X_umap' in adata.obsm:
            umap_static = True
            tsne_umap_pca_dynamic = True
        elif hasattr(adata, 'obsm') and 'X_pca' in adata.obsm:
            pca_static = True
            tsne_umap_pca_dynamic = True

        columns = adata.obs.columns.tolist()

        if len(columns) == 0:
          # If dtype is SVG then we can still show the SVG display type
          if ds.dtype == "svg-expression":
            available_display_types = {
              "scatter": scatter,
              "scatter3d": False,
              "tsne_static": tsne_static,
              "umap_static": umap_static,
              "pca_static": pca_static,
              "tsne/umap_dynamic": tsne_umap_pca_dynamic,
              # Some single cell datasets might have no columns
              "bar": True if len(columns) else False,
              "violin": True if len(columns) else False,
              "line": True if line or "time_point" in columns else False,
              "svg": svg_exists
            }
            if svg_exists:
              return available_display_types, 200

          return {
            "success": -1,
            'message': "No metadata columns found in this dataset, so plots cannot be drawn. Please choose another dataset."
          }

        if "replicate" in columns:
          columns.remove('replicate')

        columns = [col for col in columns if not col.endswith('_colors')]

        for col in columns:
          # If any of the columns are of numerical type,
          # then we can draw line plots
          if "float" in str(adata.obs[col].dtype) or "int" in str(adata.obs[col].dtype):
            line = True

          """
          # if any columns have tSNE in the name, enable support for that.
          if 'tsne'.lower() in str(col).lower():
            tsne_static = True
            tsne_umap_pca_dynamic = True

          # if any columns have UMAP in the name, enable support for that.
          if 'umap'.lower() in str(col).lower():
            umap_static = True
            tsne_umap_pca_dynamic = True

          # if any columns have PCA in the name, enable support for that.
          if 'pca'.lower() in str(col).lower():
            pca_static = True
            tsne_umap_pca_dynamic = True

          # Carlo wants to be able to plot DimRed columns this way
          if str(col).startswith('DimRed') or str(col).startswith('PC'):
            tsne_static = True
            tsne_umap_pca_dynamic = True
          """

        # if at least two columns are float or int, enable tsne/umap/pca plots
        if len([col for col in columns if "float" in str(adata.obs[col].dtype) or "int" in str(adata.obs[col].dtype)]) >= 2:
          tsne_umap_pca_dynamic = True
          tsne_static = True
          umap_static = True
          pca_static = True

        # 3-D scatter needs three continuous axes. Expression is one, and the same
        # condition as the dynamic embedding plot guarantees two more.
        scatter3d = tsne_umap_pca_dynamic

        available_display_types = {
          "scatter": scatter,
          "scatter3d": scatter3d,
          "tsne_static": tsne_static,
          "umap_static": umap_static,
          "pca_static": pca_static,
          "tsne/umap_dynamic": tsne_umap_pca_dynamic,
          # Some single cell datasets might have no columns
          "bar": True if len(columns) else False,
          "violin": True if len(columns) else False,
          "line": True if line or "time_point" in columns else False,
          "svg": svg_exists
        }

        return available_display_types, 200
