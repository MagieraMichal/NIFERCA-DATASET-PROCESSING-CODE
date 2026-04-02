import cv2
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d

# Configuration
DEBUG = True
NUMBER = 12 # record number
RECORD_LENGTH_SECONDS = 1350  # X axes range (s) for CTG


def main():
    # Load a binar mask image
    image_path = f'.../CTG_focused_{NUMBER}.png' #path to original image
    binary_mask_path = f'.../CTG__binary_{NUMBER}.png' #path to binary mask
    
    image = cv2.imread(image_path, cv2.IMREAD_GRAYSCALE)
    binary_mask = cv2.imread(binary_mask_path, cv2.IMREAD_GRAYSCALE)

    if binary_mask is None:
        raise FileNotFoundError(f"Binary mask not found: {binary_mask_path}")

    # Manual selection of the points
    plt.imshow(image, cmap='gray')
    plt.title('Choose the predifined points from the grid')
    y_grid_points = plt.ginput(n=8, timeout=0) # Number of calibration values (bpm)
    plt.close()

    y_values = [115, 120, 125, 130, 135, 140, 145, 150]  # values of bpm to select


    y_pixels = [point[1] for point in y_grid_points]

    y_interpolator = interp1d(y_pixels, y_values, kind='linear', fill_value='extrapolate')
    
    height, width = binary_mask.shape
    curve_y = np.full(width, np.nan)

    for x in range(width):
        column = np.where(binary_mask[:, x] > 0)[0]
        if len(column) > 0:
            curve_y[x] = column.min()


    # Interpolation
    valid_indices = ~np.isnan(curve_y)
    x_valid = np.arange(width)[valid_indices]
    y_valid = curve_y[valid_indices]

    if len(x_valid) == 0:
        raise ValueError("None of the points were found on the mask.")

    interpolator = interp1d(x_valid, y_valid, kind='linear', fill_value='extrapolate')
    y_interpolated = interpolator(np.arange(width))

    y_scaled = y_interpolator(y_interpolated)

    x_time = np.linspace(0, RECORD_LENGTH_SECONDS, width)

  #plot
    if DEBUG:
        plt.figure(figsize=(24, 6))
        plt.imshow(image, cmap='gray', aspect='equal', extent=[0, RECORD_LENGTH_SECONDS, max(y_values), min(y_values)])
        plt.plot(x_time, y_scaled, color='red', linewidth=1.5, label='digitalized trace')
        plt.title('Interpolated trace on the top of original image')
        plt.xlabel('Time (s)')
        plt.ylabel('fHR (bpm)')
        plt.legend()
        plt.show()

    # save
    scaled_graph_data = pd.DataFrame({
        'X': x_time,
        'Y': y_scaled
    })
    output_path = f'.../CTG_digital_{NUMBER}.csv'
    scaled_graph_data.to_csv(output_path, index=False, sep=";", encoding="cp1250")

if __name__ == "__main__":
    main()