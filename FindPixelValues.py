#!/usr/bin/env python
# coding: utf-8

import numpy as np
import tarfile
from astropy.io import fits
from astropy.utils.data import get_pkg_data_filename
import matplotlib.pyplot as plt

def FindPixelValues(file_loc, file_name, x_min, x_max, y_min, y_max, boxwidth, boxheight, outputfile, percentdif):

    print(file_loc+file_name)

    image_file = get_pkg_data_filename(file_loc+file_name)
    hdul = fits.open(image_file)
    image_data = fits.getdata(image_file,ext=0)


    fits.getheader(image_file,ext=0)
    filename =(image_file)
    hdul = fits.open(filename)
    data = hdul[0].data

    #calculating rms 
    def calc_rms(xmin, xmax, ymin, ymax):
        sum = 0
        for x in range(xmin, xmax+1):
            for y in range(ymin, ymax+1):
                sum = sum + (data[x,y])**2

        n = (xmax-xmin+1)*(ymax-ymin+1)
        rms = (sum/n)**0.5

        return rms

    rms = calc_rms(x_min, x_max, y_min, y_max)
    
#     ##maybe don't need?
#     a= np.where(data >= 5*rms)
#     coords = np.concatenate([a[0][:,None],a[1][:,None]], axis=1)
#     coords = coords.tolist()
#     pixel_val = []
#     for x,y in coords:
#         pixel_val.append(data[x,y])
        
    
          
    all_pixels = np.where(data >= -np.inf)
    coords_all = np.concatenate([all_pixels[1][:,None],all_pixels[0][:,None]], axis=1)
    coords_all = coords_all.tolist()
    pixel_val_all = []
    for x,y in coords_all:
        pixel_val_all.append(data[x,y])

    center_pixel = int((np.squeeze(data[0].shape))/2)
    boxw = int(boxwidth/2)
    boxh = int(boxheight/2)
    
    box_pixel_arrw = np.arange(center_pixel-boxw, center_pixel+boxw)
    box_pixel_arrh = np.arange(center_pixel-boxh, center_pixel+boxh)
    
    ##coords and pixels of center box
    coords_box = []
    for p in box_pixel_arrh:
        for q in box_pixel_arrw:
            coords_box.append([p,q])

    pixel_val_box = []
    for x,y in coords_box:
        pixel_val_box.append(data[x,y])
     
    ## selecting emission pixels from box
    b= np.where(pixel_val_box >= 5*rms)
    coords_box_em = np.array(coords_box)[b]
    coords_box_em.shape

    pixel_val_box_emission = []
    for x,y in coords_box_em:
        pixel_val_box_emission.append(data[x,y])

    coords_box_emission = coords_box_em.T.tolist()

    pixelsum = np.sum(pixel_val_box_emission)
    
    #### file of pixel values  + locations
        # np.savetxt(outputfile+file_name[0:14]+'_emissionpixels.txt',np.array([a[1], a[0], pixel_val]).T, fmt = ['%i','%i','%.12f'])
    ####idk why the x,y is backwards
    np.savetxt(outputfile+file_name[0:14]+'_centerbox_emissionpixels.txt',np.array([coords_box_emission[1], coords_box_emission[0], pixel_val_box_emission]).T, fmt = ['%i','%i','%.12f'])
    np.savetxt(outputfile+ file_name[0:14]+'_allpixels.txt',np.array([all_pixels[0], all_pixels[1], pixel_val_all]).T, fmt = ['%i','%i','%.12f'])
    np.savetxt(outputfile+file_name[0:14]+'_extended.txt',np.array([coords_box_emission[1], coords_box_emission[0], pixel_val_box_emission]).T, fmt = ['%i','%i','%.12f']) #temporary, gets overwritten later

     
    # from fits files
    a = .0015
    b = .0015
    dx = 0.0005
    dy = 0.0005
    pixperbeam = (np.pi/(4*np.log(2)))*((a*b)/(dx*dy))
    fluxdensity = pixelsum/pixperbeam

############   
### Extended Selection (very much not the most efficient way prob but it works) 
   
    percentinc = percentdif
    loop_num =0
    tempsum = pixelsum

    
    while percentdif >= percentinc:
        orig_box_emx = np.loadtxt(outputfile+file_name[0:14]+'_extended.txt')[:,0].astype(int)
        orig_box_emy = np.loadtxt(outputfile+file_name[0:14]+'_extended.txt')[:,1].astype(int)
    
        em_coords = list(zip(orig_box_emx, orig_box_emy))
        ppx = orig_box_emx
        ppy =orig_box_emy
    
        bound_pix = []
        for i in range(0,len(ppx)):
            if ([ppx[i]+1,ppy[i]+1] != [ppx[i],ppy[i]]):
                bound_pix.append([ppx[i]+1,ppy[i]+1])
            if ([ppx[i]-1,ppy[i]-1] != [ppx[i],ppy[i]]):
                bound_pix.append([ppx[i]-1,ppy[i]-1])
            if ([ppx[i]+1,ppy[i]-1] != [ppx[i],ppy[i]]):
                bound_pix.append([ppx[i]+1,ppy[i]-1])
            if ([ppx[i]-1,ppy[i]+1] != [ppx[i],ppy[i]]):
                bound_pix.append([ppx[i]-1,ppy[i]+1])
        
        x, y = zip(*bound_pix)
        a = list(set(map(tuple,list(zip(x,y)))))
        ppxx, ppyy = zip(*a)
    
        extended_emission = []
        for y,x in a:  ## once again don't know why it's flipped but it is
            extended_emission.append(data[x,y])
        
        pixelsum_ex = np.sum(extended_emission)
        percentdif = ((pixelsum_ex-tempsum)/tempsum)*100

        if percentdif >= percentinc:
            np.savetxt(outputfile+file_name[0:14]+'_extended.txt',np.array([ppxx, ppyy, extended_emission]).T, fmt = ['%i','%i','%.12f'])

            loop_num = loop_num+1
            print('iteration: ' +str(loop_num))
            print('percent increase from prev iteration: '+ str(percentdif))

            print('pixel sum at iteration ' + str(loop_num) + ': ' + str(pixelsum_ex))
            tempsum = pixelsum_ex
    ## while loop ends
    
    extended_em = np.loadtxt(outputfile+file_name[0:14]+'_extended.txt')[:,2]
    pixelsum_ex = np.sum(extended_em)

    print(' ')

    print('rms val: ' + str(rms))
    print('max pixel val: ' + str(np.max(data)))
    print('max pixel loc: ' + str(coords_all[np.argmax(data)]))
    
    print(' ')

    print('num emission pixels: ' + str(len(pixel_val_box_emission)))
    print('preliminary sum of pixel values: ' + str(pixelsum))
    print('extended sum of pixel values: ' + str(pixelsum_ex))
    print(' ')

    print('pixels per beam: ' + str(pixperbeam))
    print('1.4 GHz flux density: ' + str(fluxdensity))
    
    
def plotPixels(outputfile_loc, file_name, box_width, box_height):
    readfile = file_name[0:14] + '_centerbox_emissionpixels.txt'
    xpix = np.loadtxt(outputfile_loc+readfile)[:,0].astype(int)
    ypix = np.loadtxt(outputfile_loc+readfile)[:,1].astype(int)

    readfile_ex =file_name[0:14] + '_extended.txt'
    xpix_ex = np.loadtxt(outputfile_loc+readfile_ex)[:,0].astype(int)
    ypix_ex = np.loadtxt(outputfile_loc+readfile_ex)[:,1].astype(int)

    fig, ax = plt.subplots(figsize=(box_width/25, box_height/25))
    ax.scatter(xpix_ex,ypix_ex)
    ax.scatter(xpix,ypix)
    ax.set_xlim(250-box_width/2, 250+box_width/2)
    ax.set_ylim(250-box_height/2,250+box_height/2)

