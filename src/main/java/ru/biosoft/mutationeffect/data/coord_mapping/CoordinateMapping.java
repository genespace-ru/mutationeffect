package ru.biosoft.mutationeffect.data.coord_mapping;

import java.util.Collection;
import java.util.Collections;
import java.util.HashSet;
import java.util.Set;

import ru.biosoft.mutationeffect.data.Interval;

public interface CoordinateMapping
{
    /**
     * Map coordinates from one coordinate system to another
     * @param x coordinates in source coordinate system
     * @return coordinates in destination coordinate system, -1 if undefined
     */
    int get(int x);

    /**
     * Domain of definition on source coordinate system.
     * @return
     */
    Interval getInputBounds();
    
    /**
     * Range of values returned by CoordinateMapping.get method
     * @return
     */
    Interval getOutputBounds();
    

    default Collection<Integer> mapInterval(Interval interval)
    {
        Set<Integer> result = Collections.emptySet();
        for( int i = 0; i < interval.getLength(); i++ )
        {
            int y = get( interval.from + i );
            if( y == -1 )
                continue;
            int mapped = y - i;
            if(result.isEmpty())
            {
                result = Collections.singleton( mapped );
            }
            else
            {
                if(result.size() == 1)
                {
                    if(!result.contains( mapped ))
                    {
                        result = new HashSet<>(result);
                        result.add(mapped);
                    }
                }
                else
                    result.add(mapped);
            }
        }
        return result;
    }

    /*
     * Find first mappable coordinate to the left of x and map it
     * @param x coordinates in source coordinate system
     * @return coordinates in destination coordinate system, -1 if undefined
     */
	default int getL(int x)
	{
		for(int z = x; z >= getInputBounds().from; z--)
		{
			int mapped = get(x);
			if(mapped != -1)
				return mapped;
		}
		return -1;
	}
	
	/*
     * Find first mappable coordinate to the left of x and map it
     * @param x coordinates in source coordinate system
     * @return coordinates in destination coordinate system, -1 if undefined
     */
	default int getR(int x)
	{
		for(int z = x; z <= getInputBounds().to; z++)
		{
			int mapped = get(x);
			if(mapped != -1)
				return mapped;
		}
		return -1;
	}
}