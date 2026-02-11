import os
import io
import json
import logging
from numpy import random
import re
import omero
import numpy as np
import pandas as pd
from tqdm import tqdm
from PIL import Image
from omero.gateway import BlitzGateway
from shapely import affinity,plotting
from shapely.geometry import Point, mapping
from shapely.geometry.polygon import Polygon
import matplotlib.pyplot as plt
import fire

log = logging.getLogger(__name__)

def _parse_omero_affine_transform(t):
    """
    Parse OMERO shape transform into 6 affine params [a, b, c, d, e, f]
    matching OMERO's SVG-like 'matrix(a b c d e f)' convention:

        x' = a*x + c*y + e
        y' = b*x + d*y + f

    Returns None if no usable transform is present.
    """
    if t is None:
        return None

    # OMERO gateway objects usually expose .val or ._val
    if hasattr(t, "val"):
        t = t.val
    elif hasattr(t, "_val"):
        t = t._val

    if t is None:
        return None

    s = str(t).strip()
    if not s or s.lower() in {"none", "null"}:
        return None

    # Accept: "matrix(a b c d e f)" or "matrix(a,b,c,d,e,f)" or just "a b c d e f"
    m = re.search(r"matrix\s*\(\s*([^)]+)\s*\)", s, flags=re.IGNORECASE)
    inside = m.group(1) if m else s

    # Split on commas and/or whitespace
    parts = [p for p in re.split(r"[,\s]+", inside.strip()) if p]
    if len(parts) != 6:
        return None

    try:
        return [float(x) for x in parts]
    except ValueError:
        return None


def get_corners_rectangle(primary_shape):
    """
    Convert an OMERO RectangleI into corner points compatible with shapely Polygon.
    Returns a list of [x, y] points (not closed; shapely will close it).

    Handles OMERO rectangle definition (x,y,width,height) and applies an optional
    OMERO affine transform if present.
    """
    x = float(primary_shape.getX()._val)
    y = float(primary_shape.getY()._val)
    w = float(primary_shape.getWidth()._val)
    h = float(primary_shape.getHeight()._val)

    # Top-left, top-right, bottom-right, bottom-left
    pts = np.array([
        [x,     y],
        [x + w, y],
        [x + w, y + h],
        [x,     y + h],
    ], dtype=float)

    # Apply OMERO affine transform if present
    t = None
    try:
        t = primary_shape.getTransform()
    except Exception:
        t = None

    aff = _parse_omero_affine_transform(t)
    if aff is None:
        return pts.tolist()

    a, b, c, d, e, f = aff
    M = np.array([[a, c, e],
                  [b, d, f],
                  [0, 0, 1]], dtype=float)

    pts_h = np.column_stack([pts, np.ones(len(pts))])  # Nx3
    out = (M @ pts_h.T).T[:, :2]
    return out.tolist()



def get_ellipse_points(primary_shape, num_points = 1000):
    center = [primary_shape.getX()._val, primary_shape.getY()._val]
    radius_x = primary_shape.getRadiusX()._val; radius_y = primary_shape.getRadiusY()._val
    t = np.linspace(0, 2 * np.pi, num_points, endpoint=False)  # endpoint=False to avoid repeating the first/last point
    x = center[0] + radius_x * np.cos(t)
    y = center[1] + radius_y * np.sin(t)
    points = np.column_stack((x, y))
    return points

def make_first_letter_upper(some_string):
    if some_string[0].isupper() == False:
        some_string = some_string[0].upper() + some_string[1:]
    return some_string


def safe_float_convert(xy):
    try:
        return [float(x) for x in xy.split(",")]
    except ValueError:
        return None 

def rename_ROI(old_name):
    name = old_name
    if name == '': name = 'Not_Labelled'
    name = name.replace('/', '-')
    name = make_first_letter_upper(name)
    return str(name)

def collect_ROIs_from_OMERO(omero_username, omero_password, omero_host, omero_image_id):
    ROIs = []
    log.info(f"Connecting to OMERO at {omero_host}")
    with BlitzGateway(omero_username, omero_password, host=omero_host, secure=True) as conn:
        # search image
        log.info(f"Looking for ImageId {omero_image_id}")
        conn.SERVICE_OPTS.setOmeroGroup('-1')
        image = conn.getObject("Image", omero_image_id)
        # set group for image
        log.info(f"Found image id={image.id} name='{image.name}'")
        log.info(f"Found image in group id={image.details.group.id.val} name='{image.details.group.name.val}'")
        
        log.info(f"Storing rendered thumbnail in memory for QC")
        img_data = image.getThumbnail() #tiny preview image
        rendered_thumb = Image.open(io.BytesIO(img_data))
        
        group_id = image.details.group.id #check group id
        conn.setGroupForSession(group_id.val)
        # get image ROIs
        roi_service = conn.getRoiService()
        log.info("Retrieving ROIs")
        result = roi_service.findByImage(image.id, None)
        #result has property roi - for one given image id
        for roi in result.rois:

            primary_shape = roi.getPrimaryShape()
            name = primary_shape.getTextValue().val
            #if ROI name is empty - renamed to "Non_labelled", makes sure first letter is capital, if additional csv provided - unified all different ROIs name into one
            name = rename_ROI(name)
           
            #, separates x and y and  space separates points in "safe" manner - do not use randomly occuring "" strings
            if primary_shape.__class__.__name__ == 'PolygonI':
                points = [pt for pt in (safe_float_convert(xy) for xy in primary_shape.getPoints().val.split(" ")) if pt is not None]
                ROIs.append({
                "name": name,
                "points": points
                })
            elif primary_shape.__class__.__name__ == 'RectangleI':
                points = get_corners_rectangle(primary_shape)
                ROIs.append({
                "name": name,
                "points": points
                })
            elif primary_shape.__class__.__name__ == 'EllipseI':
                points = get_ellipse_points(primary_shape)
                ROIs.append({
                "name": name,
                "points": points
                })
            else:
                log.info(f"Warning! Object '{name}' has unknown class: {primary_shape.__class__.__name__}")
                pass
            log.debug(f"Found ROI id={roi.id.val} name='{name}' type={primary_shape.__class__.__name__}")

    log.info(f"Found {len(ROIs)} ROIs in total")
    return ROIs, image

def rotate_flip_polygon(polygon, img_center, rot_angle, flipX=False, flipY=False):
    angle = np.deg2rad(rot_angle)
    move1_matrix = np.array([[1,0,img_center[0]],[0,1,img_center[1]], [0,0,1]])
    rot_matrix = np.array([[np.cos(angle), -np.sin(angle), 0],
                          [np.sin(angle), np.cos(angle), 0],
                          [0,0,1]])
    flip_matrix = np.eye(3,3)
    if flipX: flip_matrix[0,0] = -1
    if flipY: flip_matrix[1,1] = -1  
    if np.abs(rot_angle) == 90 or np.abs(rot_angle) == 270:
        move2_matrix = np.array([[1,0,-img_center[1]],[0,1,-img_center[0]], [0,0,1]])
    else:
        move2_matrix = np.array([[1,0,-img_center[0]],[0,1,-img_center[1]], [0,0,1]])
    
    tr_mat = np.dot(move1_matrix, rot_matrix)
    tr_mat = np.dot(tr_mat, flip_matrix)
    tr_mat = np.dot(tr_mat, move2_matrix)
    #print(tr_mat)
    matrix_elements = [tr_mat[0,0], tr_mat[0,1], tr_mat[1,0], tr_mat[1,1], tr_mat[0,2], tr_mat[1,2]]
    return affinity.affine_transform(polygon, matrix_elements)

def rotate_flip_all_polygons(ROIs, image, rot_angle, flipX, flipY):
    New_polygons = []
    for roi in ROIs:
        polygon = rotate_flip_polygon(Polygon(roi['points']), [image.getSizeX()/2, image.getSizeY()/2], rot_angle, flipX, flipY)
        New_polygons.append(polygon)
    return New_polygons


def assign_cell_to_annotation(segmentation_table, ROIs, New_polygons, column_name_x, column_name_y, pixelsize):
    annotations = []
    log.info(f"Calling cell positions inside ROIs.")
    for barcode,row in tqdm(segmentation_table.iterrows(), total=segmentation_table.shape[0]):
        roi_annoation = []
        #for roi in ROIs:
        for roi, polygon in zip(ROIs, New_polygons):
            #print(roi)
            #polygon = Polygon(roi['points'])
            point = Point([row[column_name_x]/pixelsize,row[column_name_y]/pixelsize])
            if polygon.contains(point):
                roi_annoation.append(roi['name'])
        if not roi_annoation:
            roi_annoation = ["N-A"]
        # why ";".join? because some annotations may overlap for the same spot/barcode
        # in that case we capture all and merge them with ';' 
        annotations.append([ barcode, "; ".join(set(roi_annoation)) ])
    return annotations


def save_annotations_to_csv(annotations, output_path, extra_df):
    # Convert to DataFrame
    df = pd.DataFrame(annotations, columns=["barcode", "annotation"])
    df['cell_id'] = extra_df['cell_id']
    df = df.set_index('cell_id')
    # Save as CSV
    df.to_csv(output_path, index=False)

def plot_small_image(segmentation_table, out_folder, sample_name, column_name_x, column_name_y):
    i=0
    ann_list_unique = list(set(segmentation_table['annotation']))
    fig, axs = plt.subplots(1, 1, figsize=(20, 20))
    for name_roi in ann_list_unique:
        #index_list = list(filter(lambda x: ann_list[x] == name_roi, range(len(ann_list))))
        sub_segm_table = segmentation_table[segmentation_table['annotation']==name_roi]
        random_color =  [random.randint(100)/100, random.randint(100)/100, random.randint(100)/100]
        plt.scatter(sub_segm_table[column_name_x], sub_segm_table[column_name_y], color = random_color, s =1)
    path_fig = out_folder + '/' + sample_name[:-2] + '.png'
    plt.axis('equal')
    plt.gca().invert_yaxis()
    axs.legend(ann_list_unique, fontsize = 15, markerscale = 5)
    plt.savefig(path_fig, format="jpg", dpi = 300)


def add_annotations_to_table(segmentation_table, annotations):
    ann_list = []
    for a in annotations:
        ann_list.append(a[1])
    segmentation_table['annotation'] = ann_list
    
    return segmentation_table

def save_polygons_to_json(polygons, ROIs, filename):
    """
    Save a list of shapely Polygon objects into a JSON file in GeoJSON format.

    Args:
    polygons (list): List of shapely.geometry.Polygon objects.
    filename (str): Path to the output JSON file.
    """
    # Convert polygons to GeoJSON-like format
    geojson_data = {
        "type": "FeatureCollection",
        "features": []
    }
    for poly,roi in zip(polygons, ROIs):
        feature = {
            "type": "Feature",
            "name": roi['name'],
            "geometry": mapping(poly),  # Convert shapely Polygon to GeoJSON format
            "properties": {}            # Add any attributes here if needed
        }
        geojson_data["features"].append(feature)
    # Save to JSON file
    with open(filename, 'w') as f:
        json.dump(geojson_data, f, indent=2)

def main(sample_name, omero_image_id, omero_username, omero_password, out_folder,  
        xenium_bundle_path = None, save_images = False, pixelsize = 0.21, rot_angle = 0, flipX = False, flipY = False,  
        omero_host = "wsi-omero-prod-02.internal.sanger.ac.uk", column_name_x = 'x_centroid', column_name_y = 'y_centroid',
        save_polygons = True, save_csv = True, overwrite_xenium_bundle = False):
    
    #initialization

    ROIs, image = collect_ROIs_from_OMERO(omero_username, omero_password, omero_host, omero_image_id)
    
    if len(ROIs) == 0:
        print('0 ROIs were found! Check whether you have any annotations in OMERO or are you owner of dataset?')
    else:
        print('Working on sample: ' + sample_name)
        
        if rot_angle!=0 and flipX!=False and flipY!=False:
            New_polygons = rotate_flip_all_polygons(ROIs, image, rot_angle, flipX, flipY)
        else:
            New_polygons = []
            for roi in ROIs:
                New_polygons.append(Polygon(roi['points']))
        
        if save_polygons:
            save_polygons_to_json(New_polygons, ROIs, os.path.join(out_folder, sample_name + '.json'))
        
        if xenium_bundle_path:
            segmentation_csv_path = os.path.join(xenium_bundle_path, 'cells.csv.gz')
            segmentation_table = pd.read_csv(segmentation_csv_path)
            annotations = assign_cell_to_annotation(segmentation_table, ROIs, New_polygons, column_name_x, column_name_y, pixelsize)
            if save_csv:
                path_csv = os.path.join(out_folder, sample_name + '.csv')
                save_annotations_to_csv(annotations, path_csv, segmentation_table)
            segmentation_table = add_annotations_to_table(segmentation_table, annotations)
            if overwrite_xenium_bundle:
                path_csv = os.path.join(out_folder, sample_name + '_cells.csv')
                segmentation_table = segmentation_table.set_index('cell_id')
                #segmentation_table.to_csv(path_csv)
                segmentation_table.to_csv(segmentation_csv_path)
            if save_images:
                plot_small_image(segmentation_table, out_folder, sample_name, column_name_x, column_name_y)
            
        

if __name__ == "__main__":
    fire.Fire(main) 